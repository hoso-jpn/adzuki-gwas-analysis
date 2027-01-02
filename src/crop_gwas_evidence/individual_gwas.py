"""Run a bounded, dense LMM (quantitative) or logistic GLMM (0/1) on explicit individual data."""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import numpy as np

from crop_gwas_evidence.external_summary import (
    REQUIRED_COLUMNS,
    adjust_and_cluster,
    normalize_row,
)
from crop_gwas_evidence.individual_inputs import load_config, load_individual_inputs
from crop_gwas_evidence.kinship import kinship_for_chromosome, kinship_matrix
from crop_gwas_evidence.logistic_mixed_model import ENGINE as BINARY_ENGINE
from crop_gwas_evidence.logistic_mixed_model import (
    LogisticNullModel,
    fit_null_logistic,
    test_marker_logistic,
)
from crop_gwas_evidence.mixed_model import ENGINE, FloatArray, NullModel, fit_null, test_marker
from crop_gwas_evidence.provenance import (
    finish_provenance,
    generation_environment,
    input_checksums,
    output_transaction,
    write_json,
)
from crop_gwas_evidence.reference import load_reference_bundle
from crop_gwas_evidence.summary_reporting import write_summary_artifacts
from crop_gwas_evidence.tables import write_tsv

BINARY_REPORT_TEXT = (
    "Individual-level binary-trait GWAS was run with an experimental logistic mixed-model "
    "score test (PQL null fit, kinship random effect). See model.json for the engine, kinship, "
    "covariates and null-fit diagnostics. Effects are one-step log-odds approximations and "
    "p-values use the 1-df normal approximation without saddlepoint correction. "
    "Global kinship includes the tested markers and can cause proximal contamination. "
)


def _fit(
    binary: bool, phenotype: FloatArray, covariates: FloatArray, kinship: FloatArray
) -> NullModel | LogisticNullModel:
    if binary:
        return fit_null_logistic(phenotype, covariates, kinship)
    return fit_null(phenotype, covariates, kinship)


def _test(model: NullModel | LogisticNullModel, dosage: FloatArray) -> tuple[float, float, float]:
    if isinstance(model, LogisticNullModel):
        return test_marker_logistic(model, dosage)
    return test_marker(model, dosage)


def _null_summary(model: NullModel | LogisticNullModel) -> dict[str, Any]:
    if isinstance(model, LogisticNullModel):
        return {"random_effect_variance": model.tau, "null_reml_boundary": model.boundary}
    return {"covariance_ratio": model.delta, "null_reml_boundary": model.boundary}


def run_individual_gwas(
    *,
    genotypes: Path,
    phenotypes: Path,
    samples: Path,
    variants: Path,
    config_path: Path,
    bundle_path: Path,
    output_dir: Path,
) -> None:
    bundle = load_reference_bundle(bundle_path)
    config = load_config(config_path, bundle)
    inputs = {
        "genotypes": genotypes,
        "phenotypes": phenotypes,
        "samples": samples,
        "variants": variants,
        "config": config_path,
        "reference_bundle": bundle_path,
        "reference_fasta": bundle.fasta,
    }
    initial, environment = input_checksums(inputs), generation_environment()
    data = load_individual_inputs(
        genotypes=genotypes,
        phenotypes=phenotypes,
        samples=samples,
        variants=variants,
        bundle=bundle,
        config=config,
    )
    called = np.sum(~np.isnan(data.dosage), axis=0)
    frequency = np.divide(
        np.nansum(data.dosage, axis=0), 2 * called, out=np.zeros(len(called)), where=called > 0
    )
    missing = 1 - called / len(data.sample_ids)
    retained: list[int] = []
    marker_qc: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []
    for index, marker in enumerate(data.markers):
        reasons = []
        if called[index] == 0:
            reasons.append("no_observed_calls")
        if frequency[index] in (0, 1):
            reasons.append("monomorphic")
        if min(frequency[index], 1 - frequency[index]) < config["min_maf"]:
            reasons.append("below_min_maf")
        if missing[index] > config["max_marker_missing"]:
            reasons.append("marker_missingness")
        row = {
            "marker_id": marker["marker_id"],
            "source_row": index + 2,
            "observed_calls": int(called[index]),
            "missing_fraction": float(missing[index]),
            "alt_frequency": float(frequency[index]),
            "status": "excluded" if reasons else "retained",
            "reason": ";".join(reasons),
        }
        marker_qc.append(row)
        if reasons:
            excluded.append({"source_row": index + 2, "reason": row["reason"]})
        else:
            retained.append(index)
    if len(retained) < 2:
        raise ValueError("fewer than two polymorphic markers remain after QC")
    af = frequency[retained]
    genotype = data.dosage[:, retained].copy()
    genotype = np.where(np.isnan(genotype), 2 * af, genotype)
    kinship = kinship_matrix(genotype, af)
    covariates = data.covariates
    pcs = np.empty((len(data.sample_ids), 0))
    eigenvalues: list[float] = []
    if config["n_pcs"]:
        values, vectors = np.linalg.eigh(kinship)
        if config["n_pcs"] > np.count_nonzero(values > max(float(values.max()), 1) * 1e-10):
            raise ValueError("requested PCs exceed positive kinship rank")
        pcs = vectors[:, ::-1][:, : config["n_pcs"]].copy()
        # Resolve the arbitrary sign so exported scores are stable on a fixed eigensystem.
        for col in range(pcs.shape[1]):
            if pcs[int(np.argmax(np.abs(pcs[:, col]))), col] < 0:
                pcs[:, col] *= -1
        eigenvalues = [float(v) for v in values[::-1][: config["n_pcs"]]]
        covariates = np.column_stack((covariates, pcs))
    binary = config["trait_type"] == "binary"
    model = _fit(binary, data.phenotype, covariates, kinship)
    chromosome_models = {}
    loco_metadata = []
    if config["kinship_mode"] == "loco":
        chromosomes = [data.markers[index]["chr"] for index in retained]
        for chromosome in dict.fromkeys(chromosomes):
            local_k, n_background = kinship_for_chromosome(genotype, af, chromosomes, chromosome)
            local_model = _fit(binary, data.phenotype, covariates, local_k)
            chromosome_models[chromosome] = local_model
            loco_metadata.append(
                {
                    "chromosome": chromosome,
                    "n_background_markers": n_background,
                    **_null_summary(local_model),
                }
            )
    meta = {
        key: config[key]
        for key in (
            "dataset_id",
            "cohort_id",
            "analysis_id",
            "reference",
            "assembly_id",
            "species",
            "trait",
            "trait_unit",
            "trait_coding",
        )
    }
    effect_scale = "log_odds" if binary else config["trait_unit"]
    meta.update(
        test="PQL_logistic_GLMM_score" if binary else "null_REML_LMM_t_approximation",
        effect_type="beta",
        effect_scale=effect_scale,
        standard_error_scale=effect_scale,
        effect_strand="forward",
        target_effect_allele="ALT",
        sample_size_definition="analyzed_individuals_after_mean_imputation",
        columns={
            key: key for key in (*REQUIRED_COLUMNS, "effect_allele_frequency", "neg_log10_pvalue")
        },
    )
    # The score statistic is asymptotically chi-square with 1 df under the null model. The t test
    # has no such statistic: its p-values are mapped to 1-df chi-square values, for lambda GC only.
    meta.update(
        chi_square_df=1,
        chi_square_basis="1-df score test of the logistic GLMM null"
        if binary
        else "two-sided t-test p-values converted to 1-df chi-square values",
    )
    rows: list[dict[str, Any]] = []
    associations: list[dict[str, Any]] = []
    for offset, index in enumerate(retained):
        marker = data.markers[index]
        try:
            marker_model = chromosome_models.get(marker["chr"], model)
            beta, se, logp = _test(marker_model, genotype[:, offset])
        except ValueError as exc:
            if str(exc) != "marker is collinear with covariates":
                raise
            marker_qc[index].update(status="excluded", reason="collinear_with_covariates")
            excluded.append({"source_row": index + 2, "reason": "collinear_with_covariates"})
            continue
        association = {
            **marker,
            "effect_allele": marker["alt"],
            "other_allele": marker["ref"],
            "effect": beta,
            "standard_error": se,
            "pvalue": math.pow(10, -logp),
            "neg_log10_pvalue": logp,
            "sample_size": len(data.sample_ids),
            "effect_allele_frequency": float(af[offset]),
        }
        associations.append(association)
        # Underflowed p is explicit: normalize_row requires the original log p and never clamps it.
        row = normalize_row(
            {k: str(v) for k, v in association.items()},
            meta,
            bundle,
            row_number=index + 2,
            source_sha256=initial["genotypes"],
        )
        row["pvalue_source"] = (
            "individual_engine_log_normal_score_tail" if binary else "individual_engine_log_t_tail"
        )
        rows.append(row)
        marker_qc[index]["status"] = "tested"
    if not rows:
        raise ValueError("no testable markers remain after covariate projection")
    phenotype_warnings = []
    if data.phenotype_input["observation_design"] == "line_mean":
        phenotype_warnings.append(
            "phenotype is a declared line mean/BLUE treated as one value per line; "
            "stage-1 uncertainty is not propagated"
        )
        if not data.phenotype_input["equal_replication"]:
            phenotype_warnings.append(
                "unequal n_observations per line; residuals are not weighted by replication"
            )
    contigs = [contig.name for contig in bundle.contigs]
    candidates = adjust_and_cluster(
        rows,
        alpha=config["alpha"],
        fdr_level=config["fdr_level"],
        clustering_distance=config["clustering_distance"],
        contig_order=contigs,
    )
    is_global = config["kinship_mode"] == "global"
    boundary = (
        model.boundary if is_global else any(item["null_reml_boundary"] for item in loco_metadata)
    )
    engine_fields: dict[str, Any]
    null_fields: dict[str, Any]
    if isinstance(model, LogisticNullModel):
        engine_fields = {
            "engine": BINARY_ENGINE,
            "status": "experimental",
            "model": "logit P(y=1) = intercept + covariates + PC + beta*ALT_dosage + u; "
            "u ~ N(0, tau K)",
        }
        null_fields = {
            "null_fit": "PQL with average-information REML updates of tau (GMMAT formulation)",
            "random_effect_variance": model.tau if is_global else None,
            "null_reml_boundary": boundary,
            "null_fit_iterations": model.iterations,
            "n_cases": model.n_cases,
            "n_controls": model.n_controls,
            "effect": "one-step log-odds T/Var(T) from the score statistic; SE = 1/sqrt(Var(T))",
            "pvalue": "two-sided 1-df score test, normal approximation; null covariance held "
            "fixed; no saddlepoint correction",
        }
        engine_warnings = [
            "experimental binary-trait engine; no saddlepoint correction for case/control "
            "imbalance or low minor-allele counts",
            "one-step log-odds effects are score approximations, not per-marker MLEs",
        ]
    else:
        engine_fields = {
            "engine": ENGINE,
            "model": "y = intercept + covariates + PC + beta*ALT_dosage + u + e",
        }
        null_fields = {
            "covariance_ratio": model.delta if is_global else None,
            "ratio_bounds_log": [-12, 12],
            "null_reml_boundary": boundary,
            "residual_df": model.residual_df,
            "pvalue": "two-sided t; covariance ratio fitted under null and held fixed",
        }
        engine_warnings = ["approximate covariance; no per-marker REML"]
    with output_transaction(output_dir) as stage:
        diagnostics = write_summary_artifacts(
            stage,
            rows=rows,
            candidates=candidates,
            excluded=excluded,
            meta=meta,
            contig_order=contigs,
            alpha=config["alpha"],
            fdr_level=config["fdr_level"],
            analysis_origin="individual_gwas",
            origin_text=BINARY_REPORT_TEXT if binary else None,
        )
        write_tsv(stage / "association_results.tsv", associations[0].keys(), associations)
        write_tsv(stage / "marker_qc.tsv", marker_qc[0].keys(), marker_qc)
        write_tsv(stage / "sample_qc.tsv", data.sample_qc[0].keys(), data.sample_qc)
        np.save(stage / "kinship.npy", kinship, allow_pickle=False)
        write_tsv(
            stage / "sample_order.tsv", ("sample_id",), [{"sample_id": i} for i in data.sample_ids]
        )
        write_tsv(
            stage / "pc_scores.tsv",
            ("sample_id", *(f"PC{i + 1}" for i in range(pcs.shape[1]))),
            [
                {
                    "sample_id": identifier,
                    **{f"PC{col + 1}": float(pcs[row, col]) for col in range(pcs.shape[1])},
                }
                for row, identifier in enumerate(data.sample_ids)
            ],
        )
        write_json(
            stage / "model.json",
            {
                "schema_version": 1,
                **engine_fields,
                "kinship": (
                    "global VanRaden method 1: ZZ' / (2 sum(p*(1-p)))"
                    if config["kinship_mode"] == "global"
                    else "LOCO VanRaden method 1; exclude the full test chromosome"
                ),
                "exported_kinship_npy": "global K; LOCO K is reconstructed by chromosome exclusion",
                "imputation": "per-marker observed-cohort mean ALT dosage",
                **null_fields,
                "covariate_transform": data.covariate_transform,
                "phenotype_input": data.phenotype_input,
                "n_pcs": config["n_pcs"],
                "pc_eigenvalues": eigenvalues,
                "seed": "not_applicable_no_stochastic_steps",
                "n_samples": len(data.sample_ids),
                "n_input_markers": len(data.markers),
                "n_kinship_markers": len(retained),
                "n_tests": len(rows),
                "kinship_mode": config["kinship_mode"],
                "loco_models": loco_metadata,
                "commercial_validation": "not_assessed",
                "warnings": [
                    *engine_warnings,
                    "global K can cause proximal contamination"
                    if config["kinship_mode"] == "global"
                    else "LOCO excludes the test chromosome; real-cohort calibration pending",
                    "no real-cohort or target-host validation performed",
                    *phenotype_warnings,
                ],
                "configuration": config,
            },
        )
        write_json(stage / "statistical_diagnostics.json", diagnostics)
        finish_provenance(
            stage,
            operation="individual_gwas",
            inputs=inputs,
            initial=initial,
            environment=environment,
            families=[diagnostics["family"]],
            parameters={
                "engine": engine_fields["engine"],
                "configuration": config,
                "phenotype_input": data.phenotype_input,
                "n_input": len(data.markers),
                "n_tests": len(rows),
                "n_excluded": len(excluded),
                "reference": bundle.metadata(),
            },
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in (
        "genotypes",
        "phenotypes",
        "samples",
        "variants",
        "config-path",
        "bundle-path",
        "output-dir",
    ):
        parser.add_argument("--" + flag, type=Path, required=True)
    try:
        run_individual_gwas(**vars(parser.parse_args(argv)))
    except (ValueError, KeyError, OSError, np.linalg.LinAlgError) as exc:
        parser.exit(1, f"individual GWAS failed: {type(exc).__name__}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
