"""Cross-check one quantitative individual GWAS run against an external mixed-model engine.

``prepare`` exports the exact genotypes, phenotype and covariates of a finished run in
engine-neutral files. An external engine is executed separately (``scripts/external_engines``)
and builds its own kinship matrix from those files. ``evaluate`` then applies acceptance
criteria that were fixed in a file before the external engine was run.

Agreement is evidence about the arithmetic of one run. It is never a release certification.
"""

from __future__ import annotations

import argparse
import json
import math
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np

from crop_gwas_evidence.gwas_validation import IDENTITY, compare_results
from crop_gwas_evidence.loader import compute_sha256
from crop_gwas_evidence.mixed_model import ENGINE, FloatArray
from crop_gwas_evidence.provenance import (
    finish_provenance,
    generation_environment,
    input_checksums,
    output_transaction,
    validate_provenance,
    write_json,
)
from crop_gwas_evidence.tables import read_tsv, write_tsv

#: ``null_fixed``: covariance fitted once without a marker, as this package does.
#: ``per_marker``: covariance re-estimated with every marker, a different estimator.
STRATEGIES = ("null_fixed", "per_marker")
ESTIMATES = ("beta", "se", "neg_log10_pvalue")
COMPARISON_FIELDS = (*IDENTITY, "effect_allele", "other_allele", *ESTIMATES)
REQUEST_FILES = ("covariates.tsv", "dosage.tsv", "markers.tsv", "phenotype.txt")
ENGINE_FIELDS = {
    "schema_version",
    "engine",
    "version",
    "license",
    "covariance_strategy",
    "test",
    "kinship_mode",
    "request_sha256",
    "results_sha256",
}
#: Criterion name -> accepted range. The values live in a file, not in this module.
CRITERIA: dict[str, dict[str, Callable[[float], bool]]] = {
    "null_fixed": {
        "max_beta_difference_in_phenotype_sd": lambda v: 0 <= v < 1,
        "max_se_difference_in_phenotype_sd": lambda v: 0 <= v < 1,
        "max_neg_log10_pvalue_difference": lambda v: 0 <= v < 1,
    },
    "per_marker": {
        "min_neg_log10_pvalue_correlation": lambda v: 0 < v <= 1,
        "strong_signal_neg_log10_pvalue": lambda v: v > 0,
        "max_sign_disagreements_among_strong_signals": lambda v: v >= 0 and v == int(v),
        "max_relative_neg_log10_pvalue_excess_among_strong_signals": lambda v: 0 <= v < 1,
        "top_n": lambda v: v >= 1 and v == int(v),
        "min_top_n_overlap_fraction": lambda v: 0 < v <= 1,
        "max_bonferroni_significant_only_in_own": lambda v: v >= 0 and v == int(v),
        "max_unestimated_marker_fraction": lambda v: 0 <= v < 1,
    },
}


def _json_object(path: Path, name: str) -> dict[str, Any]:
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict) or type(document.get("schema_version")) is not int:
        raise ValueError(f"{name} must be a JSON object with an integer schema_version")
    if document["schema_version"] != 1:
        raise ValueError(f"unsupported {name} schema_version")
    return document


def load_criteria(path: Path) -> dict[str, dict[str, float]]:
    """Every criterion must be stated; there are no defaults to fall back on."""
    document = _json_object(path, "criteria")
    if set(document) != {"schema_version", "basis", *STRATEGIES}:
        raise ValueError("unknown/incomplete engine comparison criteria")
    if not isinstance(document["basis"], str) or not document["basis"].strip():
        raise ValueError("criteria must state how the thresholds were chosen")
    for strategy, checks in CRITERIA.items():
        values = document[strategy]
        if not isinstance(values, dict) or set(values) != set(checks):
            raise ValueError(f"criteria.{strategy} must declare exactly: " + ", ".join(checks))
        for key, accepted in checks.items():
            value = values[key]
            if (
                type(value) not in (int, float)
                or not math.isfinite(value)
                or not accepted(float(value))
            ):
                raise ValueError(f"invalid criteria.{strategy}.{key}")
    return {strategy: document[strategy] for strategy in STRATEGIES}


def _indexed(path: Path, key: str, required: tuple[str, ...]) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for row in read_tsv(path, required):
        if row[key] in rows:
            raise ValueError(f"duplicate {key}")
        rows[row[key]] = row
    return rows


def _quantitative_run(run_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    record = validate_provenance(run_dir, required=True)
    if record is None or record["operation"] != "individual_gwas":
        raise ValueError("run_dir is not an individual GWAS run")
    model: dict[str, Any] = json.loads((run_dir / "model.json").read_text(encoding="utf-8"))
    if model["engine"] != ENGINE:
        raise ValueError("only the quantitative-trait engine has a comparable external contract")
    return record, model


def prepare(
    *,
    run_dir: Path,
    genotypes: Path,
    phenotypes: Path,
    samples: Path,
    variants: Path,
    output_dir: Path,
) -> None:
    """Export the inputs of a finished run; its kinship and estimates are never exported."""
    record, model = _quantitative_run(run_dir)
    inputs = {
        "genotypes": genotypes,
        "phenotypes": phenotypes,
        "samples": samples,
        "variants": variants,
    }
    initial, environment = input_checksums(inputs), generation_environment()
    if any(initial[role] != record["inputs"][role] for role in inputs):
        raise ValueError("inputs are not the files the run was computed from")
    config = model["configuration"]
    order = [row["sample_id"] for row in read_tsv(run_dir / "sample_order.tsv", ("sample_id",))]
    # Markers collinear with the covariates are untested but still part of the kinship.
    status = {
        row["marker_id"]: row["status"]
        for row in read_tsv(run_dir / "marker_qc.tsv", ("marker_id", "status", "reason"))
        if row["status"] == "tested" or row["reason"] == "collinear_with_covariates"
    }
    used = list(status)
    if len(used) != model["n_kinship_markers"]:
        raise ValueError("marker accounting of the run is inconsistent")
    variant_rows = _indexed(variants, "marker_id", ("marker_id", *IDENTITY))
    phenotype_rows = _indexed(phenotypes, "sample_id", ("sample_id", "value"))
    sample_rows = _indexed(samples, "sample_id", ("sample_id", *config["covariates"]))
    pc_names = [f"PC{index + 1}" for index in range(config["n_pcs"])]
    pc_rows = _indexed(run_dir / "pc_scores.tsv", "sample_id", ("sample_id", *pc_names))
    calls = {}
    for row in read_tsv(genotypes, ("sample_id", *used)):
        calls[row["sample_id"]] = [row[marker] for marker in used]
    with output_transaction(output_dir) as stage:
        write_tsv(
            stage / "markers.tsv",
            ("marker_id", *IDENTITY, "tested"),
            (
                {**variant_rows[marker], "tested": int(status[marker] == "tested")}
                for marker in used
            ),
        )
        with (stage / "dosage.tsv").open("w", encoding="utf-8") as handle:
            for index, marker in enumerate(used):
                handle.write("\t".join((marker, *(calls[i][index] for i in order))) + "\n")
        (stage / "phenotype.txt").write_text(
            "".join(phenotype_rows[i]["value"] + "\n" for i in order), encoding="utf-8"
        )
        # Raw covariates: rescaling them changes neither marker effects nor p-values.
        (stage / "covariates.tsv").write_text(
            "".join(
                "\t".join(
                    (
                        "1",
                        *(sample_rows[i][name] for name in config["covariates"]),
                        *(pc_rows[i][name] for name in pc_names),
                    )
                )
                + "\n"
                for i in order
            ),
            encoding="utf-8",
        )
        write_json(
            stage / "request.json",
            {
                "schema_version": 1,
                "dataset_id": config["dataset_id"],
                "assembly_id": config["assembly_id"],
                "data_scope": config["data_scope"],
                "kinship_mode": model["kinship_mode"],
                "n_samples": len(order),
                "n_kinship_markers": len(used),
                "n_tested_markers": model["n_tests"],
                "effect_encoding": "ALT_0_1_2",
                "missing_genotypes": "NA; impute the mean ALT dosage of the called samples",
                "kinship": "centered relationship from all markers of dosage.tsv; loco leaves out "
                "the chromosome of the tested marker",
                "principal_components": "copied from the run, not recomputed by the external engine"
                if pc_names
                else "none",
                "input_sha256": initial,
                "files_sha256": {name: compute_sha256(stage / name) for name in REQUEST_FILES},
            },
        )
        finish_provenance(
            stage,
            operation="engine_comparison_request",
            inputs=inputs,
            initial=initial,
            parameters={"run_id": record["run_id"]},
            environment=environment,
            families=[],
        )


def _external_results(
    engine_dir: Path, request_path: Path, kinship_mode: str
) -> tuple[dict[str, Any], dict[str, dict[str, str]]]:
    engine = _json_object(engine_dir / "engine.json", "engine.json")
    if set(engine) != ENGINE_FIELDS or any(
        not isinstance(value, str) or not value
        for key, value in engine.items()
        if key != "schema_version"
    ):
        raise ValueError("unknown/incomplete engine.json")
    if engine["covariance_strategy"] not in STRATEGIES:
        raise ValueError("covariance_strategy must be one of: " + ", ".join(STRATEGIES))
    if engine["engine"].strip().casefold() == ENGINE.casefold():
        raise ValueError("an engine cannot be cross-checked against itself")
    if engine["request_sha256"] != compute_sha256(request_path):
        raise ValueError("external results were computed for a different request")
    if engine["results_sha256"] != compute_sha256(engine_dir / "results.tsv"):
        raise ValueError("external results changed after the engine run")
    if engine["kinship_mode"] != kinship_mode:
        raise ValueError("external engine used a different kinship mode")
    return engine, _indexed(engine_dir / "results.tsv", "marker_id", ("marker_id", *ESTIMATES))


def _concordance(
    own: FloatArray,
    external: FloatArray,
    unestimated: float,
    criteria: dict[str, float],
    alpha: float,
) -> tuple[str, list[dict[str, Any]], dict[str, Any]]:
    """Judge two different estimators by ranking, direction and effect on conclusions.

    Fixing the covariance under the null is expected to weaken strong signals, so a shortfall
    against the external engine is reported, while an excess counts against the run.
    """
    a, b = own[:, 2], external[:, 2]
    if min(float(np.ptp(a)), float(np.ptp(b))) == 0:
        raise ValueError("constant p-values cannot be compared")
    strong = np.maximum(a, b) >= criteria["strong_signal_neg_log10_pvalue"]
    opposite = np.sign(own[:, 0]) != np.sign(external[:, 0])
    relative = (a - b)[strong] / np.maximum(a, b)[strong]
    top = min(int(criteria["top_n"]), len(a))
    # Ties (markers in complete LD) count as inside the top set instead of being broken by order.
    cut_a, cut_b = (float(np.sort(x)[-top]) - 1e-6 for x in (a, b))
    overlap = min(float(np.mean(b[a >= cut_a] >= cut_b)), float(np.mean(a[b >= cut_b] >= cut_a)))
    threshold = -math.log10(alpha / len(a))
    only_own = int(((a >= threshold) & (b < threshold)).sum())
    correlation = float(np.corrcoef(a, b)[0, 1])
    excess = max(0.0, float(relative.max())) if strong.any() else None
    checks: list[dict[str, Any]] = []
    for key, observed, at_least in (
        ("min_neg_log10_pvalue_correlation", correlation, True),
        ("max_sign_disagreements_among_strong_signals", int((opposite & strong).sum()), False),
        ("max_relative_neg_log10_pvalue_excess_among_strong_signals", excess, False),
        ("min_top_n_overlap_fraction", overlap, True),
        ("max_bonferroni_significant_only_in_own", only_own, False),
        ("max_unestimated_marker_fraction", unestimated, False),
    ):
        limit = criteria[key]
        met = observed is None or (observed >= limit if at_least else observed <= limit)
        checks.append({"criterion": key, "observed": observed, "limit": limit, "met": met})
    if not all(item["met"] for item in checks):
        status = "discordant"
    else:
        # Without one strong signal, the direction and excess criteria were never exercised.
        status = "concordant" if strong.any() else "inconclusive"
    counts = {
        "strong_signals": int(strong.sum()),
        "max_relative_neg_log10_pvalue_shortfall_among_strong_signals": max(
            0.0, -float(relative.min())
        )
        if strong.any()
        else None,
        "bonferroni_neg_log10_threshold": threshold,
        "bonferroni_significant_own": int((a >= threshold).sum()),
        "bonferroni_significant_external": int((b >= threshold).sum()),
        "bonferroni_significant_only_in_external": int(((a < threshold) & (b >= threshold)).sum()),
    }
    return status, checks, counts


def evaluate(
    *, run_dir: Path, request_dir: Path, engine_dir: Path, criteria_path: Path, output_dir: Path
) -> None:
    """Apply predeclared criteria; an incomplete external result set is an error, not a subset."""
    criteria = load_criteria(criteria_path)
    record, model = _quantitative_run(run_dir)
    request_record = validate_provenance(request_dir, required=True)
    if (
        request_record is None
        or request_record["operation"] != "engine_comparison_request"
        or request_record["parameters"]["run_id"] != record["run_id"]
    ):
        raise ValueError("request_dir was not prepared from this run")
    inputs = {
        "association_results": run_dir / "association_results.tsv",
        "request": request_dir / "request.json",
        "external_results": engine_dir / "results.tsv",
        "external_engine": engine_dir / "engine.json",
        "criteria": criteria_path,
    }
    initial, environment = input_checksums(inputs), generation_environment()
    request = _json_object(inputs["request"], "request.json")
    engine, results = _external_results(engine_dir, inputs["request"], request["kinship_mode"])
    exported = {
        row["marker_id"] for row in read_tsv(request_dir / "markers.tsv", ("marker_id", "tested"))
    }
    own_rows = _indexed(
        inputs["association_results"],
        "marker_id",
        ("marker_id", *IDENTITY, "effect", "standard_error", "neg_log10_pvalue"),
    )
    if not set(results) <= exported:
        raise ValueError("external results contain markers that were not in the request")
    if not set(own_rows) <= set(results):
        missing = len(set(own_rows) - set(results))
        raise ValueError(f"external results lack {missing} tested marker(s)")
    strategy = engine["covariance_strategy"]
    rules = criteria[strategy]
    # "NA" is an external non-convergence. It is counted, and tolerated only where declared.
    unestimated = {m for m in own_rows if "NA" in (results[m][key] for key in ESTIMATES)}
    if unestimated and strategy == "null_fixed":
        raise ValueError(f"external engine did not estimate {len(unestimated)} tested marker(s)")
    strongest_unestimated = max(
        (float(own_rows[marker]["neg_log10_pvalue"]) for marker in unestimated), default=None
    )
    n_tested = len(own_rows)
    own_rows = {marker: row for marker, row in own_rows.items() if marker not in unestimated}
    own = np.array(
        [
            [float(row[key]) for key in ("effect", "standard_error", "neg_log10_pvalue")]
            for row in own_rows.values()
        ]
    )
    external = np.array([[float(results[m][key]) for key in ESTIMATES] for m in own_rows])
    if not np.isfinite(external).all() or (external[:, 1] <= 0).any() or (external[:, 2] < 0).any():
        raise ValueError("external results contain invalid beta/SE/-log10(p) values")
    phenotype = np.loadtxt(request_dir / "phenotype.txt", ndmin=1)
    phenotype_sd = float(phenotype.std(ddof=1))
    difference = np.abs(own - external)
    with output_transaction(output_dir) as stage:
        for name, values in (("own.tsv", own), ("external.tsv", external)):
            write_tsv(
                stage / name,
                COMPARISON_FIELDS,
                (
                    {
                        **row,
                        "effect_allele": row["alt"],
                        "other_allele": row["ref"],
                        **dict(zip(ESTIMATES, map(float, estimates), strict=True)),
                    }
                    for row, estimates in zip(own_rows.values(), values, strict=True)
                ),
            )
        counts: dict[str, Any] = {}
        if strategy == "null_fixed":
            tolerances = {
                "beta_atol": rules["max_beta_difference_in_phenotype_sd"] * phenotype_sd,
                "se_atol": rules["max_se_difference_in_phenotype_sd"] * phenotype_sd,
                "logp_atol": rules["max_neg_log10_pvalue_difference"],
            }
            contract = {
                "dataset_id": request["dataset_id"],
                "assembly_id": request["assembly_id"],
                "input_genotypes_sha256": initial["request"],
                "input_phenotypes_sha256": request["files_sha256"]["phenotype.txt"],
                "covariates_sha256": request["files_sha256"]["covariates.tsv"],
                "model": "quantitative LMM, one random effect",
                "covariance_strategy": f"null_fixed, {request['kinship_mode']} kinship",
                "effect_encoding": request["effect_encoding"],
                "data_scope": request["data_scope"],
            }
            plan = {
                "schema_version": 1,
                "left_sha256": compute_sha256(stage / "own.tsv"),
                "right_sha256": compute_sha256(stage / "external.tsv"),
                **tolerances,
                "left_contract": {
                    **contract,
                    "test": "two-sided t",
                    "engine": model["engine"],
                    "version": environment["packages"]["crop-gwas-evidence"] or "source",
                    "license": "MIT",
                },
                "right_contract": {
                    **contract,
                    **{key: engine[key] for key in ("test", "engine", "version", "license")},
                },
            }
            write_json(stage / "comparison_plan.json", plan)
            compare_results(
                stage / "own.tsv",
                stage / "external.tsv",
                stage / "comparison_plan.json",
                stage / "comparison",
            )
            status = json.loads((stage / "comparison/comparison.json").read_text())["status"]
            checks = [
                {"criterion": key, "observed": float(value), "limit": limit, "met": value <= limit}
                for (key, limit), value in zip(
                    tolerances.items(), map(float, difference.max(axis=0)), strict=True
                )
            ]
        else:
            status, checks, counts = _concordance(
                own,
                external,
                len(unestimated) / n_tested,
                rules,
                model["configuration"]["alpha"],
            )
        write_json(
            stage / "engine_comparison.json",
            {
                "schema_version": 1,
                "status": status,
                "commercial_status": "not_validated",
                "data_scope": request["data_scope"],
                "own_engine": model["engine"],
                "external_engine": engine,
                "kinship_mode": request["kinship_mode"],
                "null_reml_boundary": model["null_reml_boundary"],
                "n_samples": request["n_samples"],
                "n_tested_markers": n_tested,
                "n_markers_compared": len(own),
                "n_external_unestimated": len(unestimated),
                "max_own_neg_log10_pvalue_among_unestimated": strongest_unestimated,
                "phenotype_sd": phenotype_sd,
                "max_absolute_difference": dict(
                    zip(ESTIMATES, map(float, difference.max(axis=0)), strict=True)
                ),
                "median_absolute_difference": dict(
                    zip(ESTIMATES, map(float, np.median(difference, axis=0)), strict=True)
                ),
                **counts,
                "criteria_sha256": initial["criteria"],
                "checks": checks,
                "scope": "agreement of two implementations on one dataset; not evidence of causal "
                "variants, error rates in other cohorts, or binary-trait results",
            },
        )
        finish_provenance(
            stage,
            operation="engine_comparison",
            inputs=inputs,
            initial=initial,
            parameters={"run_id": record["run_id"], "criteria": rules},
            environment=environment,
            families=[],
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for command, flags in (
        ("prepare", ("run-dir", "genotypes", "phenotypes", "samples", "variants", "output-dir")),
        ("evaluate", ("run-dir", "request-dir", "engine-dir", "criteria-path", "output-dir")),
    ):
        sub = subparsers.add_parser(command)
        for flag in flags:
            sub.add_argument("--" + flag, type=Path, required=True)
    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    try:
        (prepare if command == "prepare" else evaluate)(**args)
    except (ValueError, KeyError, OSError) as exc:
        parser.exit(1, f"engine comparison failed: {type(exc).__name__}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
