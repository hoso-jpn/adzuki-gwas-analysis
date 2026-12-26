"""One quantitative or 0/1 value per sample, explicit ALT dosage and trial covariates.

A quantitative value is either a single observation or an explicitly declared line mean / BLUE
whose averaging method and provenance are part of the configuration contract. A binary (0/1)
value is always a single observation.
"""

from __future__ import annotations

import itertools
import math
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from crop_gwas_evidence.mixed_model import FloatArray
from crop_gwas_evidence.reference import ReferenceBundle, required_text
from crop_gwas_evidence.tables import read_tsv

TEXT_FIELDS = (
    "dataset_id",
    "cohort_id",
    "analysis_id",
    "reference",
    "assembly_id",
    "species",
    "trait",
    "trait_unit",
    "trait_coding",
    "trait_type",
    "design_note",
    "genotype_encoding",
    "permission_reference",
    "transfer_method",
    "retention_policy",
    "deletion_policy",
    "output_ownership",
)
DEFAULTS: dict[str, Any] = {
    "min_maf": 0.05,
    "max_marker_missing": 0.1,
    "max_sample_missing": 0.1,
    "max_samples": 1000,
    "max_markers": 100000,
    "max_genotype_cells": 5000000,
    "n_pcs": 0,
    "covariates": [],
    "alpha": 0.05,
    "fdr_level": 0.05,
    "kinship_mode": "global",
    "ploidy": 2,
    "observation_design": "one_observation_per_sample",
}
OBSERVATION_DESIGNS = ("one_observation_per_sample", "line_mean")
#: Stage-1 summaries accepted as the per-line phenotype. BLUPs are deliberately excluded:
#: they are shrunk toward the mean, and a second shrinkage by the GWAS LMM biases effects.
AVERAGING_METHODS = ("arithmetic_mean", "blue")
PHENOTYPE_SUMMARY_TEXT = ("summary_model", "software", "source_reference")
PHENOTYPE_SUMMARY_FIELDS = (
    "averaging_method",
    *PHENOTYPE_SUMMARY_TEXT,
    "source_sha256",
    "environments",
)


def _phenotype_summary(config: dict[str, Any]) -> dict[str, Any] | None:
    """Validate the required provenance of line-mean / BLUE phenotypes (Issue #42)."""
    summary = config.get("phenotype_summary")
    if config["observation_design"] != "line_mean":
        if summary is not None:
            raise ValueError("phenotype_summary requires observation_design = 'line_mean'")
        return None
    if not isinstance(summary, dict):
        raise ValueError("line-mean phenotypes require a [phenotype_summary] provenance table")
    if set(summary) != set(PHENOTYPE_SUMMARY_FIELDS):
        raise ValueError(
            "phenotype_summary must declare exactly: " + ", ".join(PHENOTYPE_SUMMARY_FIELDS)
        )
    if summary["averaging_method"] not in AVERAGING_METHODS:
        raise ValueError("averaging_method must be one of: " + ", ".join(AVERAGING_METHODS))
    for key in PHENOTYPE_SUMMARY_TEXT:
        required_text(summary, key)
    digest = summary["source_sha256"]
    if (
        not isinstance(digest, str)
        or len(digest) != 64
        or any(c not in "0123456789abcdef" for c in digest)
    ):
        raise ValueError("source_sha256 must be the lowercase SHA-256 of the per-plot source data")
    environments = summary["environments"]
    if (
        not isinstance(environments, list)
        or not environments
        or any(not isinstance(e, str) or not e for e in environments)
        or len(set(environments)) != len(environments)
    ):
        raise ValueError("environments must list unique, nonempty environment IDs")
    return {
        "observation_design": "line_mean",
        **{key: summary[key] for key in PHENOTYPE_SUMMARY_FIELDS},
        "n_environments": len(environments),
    }


TRAIT_TYPES = ("quantitative", "binary")
#: Binary traits run only when this method is named explicitly (experimental, Issue #41).
BINARY_METHODS = ("pql_logistic_glmm_score",)


def _check_trait_type(config: dict[str, Any]) -> None:
    if config["trait_type"] not in TRAIT_TYPES:
        raise ValueError("trait_type must be 'quantitative' or 'binary'")
    if config["trait_type"] == "quantitative":
        if "binary_method" in config:
            raise ValueError("binary_method applies only to trait_type = 'binary'")
        return
    if config.get("binary_method") not in BINARY_METHODS:
        raise ValueError(
            "binary traits require binary_method = 'pql_logistic_glmm_score' (experimental)"
        )
    if config.get("observation_design", DEFAULTS["observation_design"]) != (
        "one_observation_per_sample"
    ):
        raise ValueError("binary traits require one 0/1 observation per sample")


def load_config(path: Path, bundle: ReferenceBundle) -> dict[str, Any]:
    config = tomllib.loads(path.read_text())
    if type(config.get("schema_version")) is not int or config["schema_version"] != 1:
        raise ValueError("unsupported individual GWAS config schema")
    if config.get("data_use_confirmed") is not True or config.get("data_scope") not in (
        "synthetic",
        "private",
        "public",
    ):
        raise ValueError("data scope and confirmed permission are required")
    for key in TEXT_FIELDS:
        required_text(config, key)
    _check_trait_type(config)
    if config["genotype_encoding"] != "ALT_0_1_2":
        raise ValueError("v1 requires explicit ALT_0_1_2 dosage")
    bundle.check_dataset(config["dataset_id"], config["reference"], config["assembly_id"])
    if config["species"] != bundle.species:
        raise ValueError("species mismatch")
    if (
        set(config)
        - set(TEXT_FIELDS)
        - set(DEFAULTS)
        - {
            "schema_version",
            "data_use_confirmed",
            "data_scope",
            "clustering_distance",
            "binary_method",
            "phenotype_summary",
        }
    ):
        raise ValueError("unknown individual GWAS config field")
    config = {**DEFAULTS, **config}
    if (
        config["kinship_mode"] not in ("global", "loco")
        or type(config["ploidy"]) is not int
        or config["ploidy"] != 2
        or config["observation_design"] not in OBSERVATION_DESIGNS
    ):
        raise ValueError(
            "supported scope is diploid, one observation or one declared line mean per sample,"
            " global/loco K"
        )
    config["phenotype_input"] = _phenotype_summary(config) or {
        "observation_design": "one_observation_per_sample"
    }
    if config["kinship_mode"] == "loco" and config["n_pcs"] != 0:
        raise ValueError("LOCO v1 requires n_pcs=0; supply independently justified covariates")
    for key in ("max_samples", "max_markers", "max_genotype_cells", "n_pcs", "clustering_distance"):
        if type(config.get(key)) is not int or config[key] < 0:
            raise ValueError(f"{key} requires an explicit nonnegative integer")
    if config["max_samples"] < 4 or config["max_markers"] < 2:
        raise ValueError("sample/marker limits are too small")
    for key in ("min_maf", "max_marker_missing", "max_sample_missing", "alpha", "fdr_level"):
        value = config[key]
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(value)
        ):
            raise ValueError(f"invalid {key}")
    if not 0 <= config["min_maf"] <= 0.5 or not all(
        0 <= config[k] < 1 for k in ("max_marker_missing", "max_sample_missing")
    ):
        raise ValueError("QC thresholds are outside supported fractions")
    if not all(0 < config[k] < 1 for k in ("alpha", "fdr_level")):
        raise ValueError("invalid multiple testing thresholds")
    covariates = config["covariates"]
    if (
        not isinstance(covariates, list)
        or any(not isinstance(c, str) or not c for c in covariates)
        or len(set(covariates)) != len(covariates)
    ):
        raise ValueError("covariates must list unique column names")
    return config


def _unique_rows(
    path: Path, key: str, required: tuple[str, ...], limit: int
) -> dict[str, dict[str, str]]:
    result: dict[str, dict[str, str]] = {}
    for row in read_tsv(path, required):
        identifier = row[key]
        if not identifier or identifier in result:
            raise ValueError(f"empty/duplicate {key}")
        if len(result) >= limit:
            raise ValueError("input exceeds declared operating limit")
        result[identifier] = row
    return result


@dataclass
class IndividualInputs:
    sample_ids: list[str]
    markers: list[dict[str, str]]
    dosage: FloatArray
    phenotype: FloatArray
    covariates: FloatArray
    sample_qc: list[dict[str, Any]]
    covariate_transform: dict[str, dict[str, float]]
    phenotype_input: dict[str, Any] = field(default_factory=dict)


def load_individual_inputs(
    *,
    genotypes: Path,
    phenotypes: Path,
    samples: Path,
    variants: Path,
    bundle: ReferenceBundle,
    config: dict[str, Any],
) -> IndividualInputs:
    sample_rows = _unique_rows(
        samples, "sample_id", ("sample_id", "cohort_id"), config["max_samples"]
    )
    sample_ids = list(sample_rows)
    if len(sample_ids) < 4 or any(
        row["cohort_id"] != config["cohort_id"] for row in sample_rows.values()
    ):
        raise ValueError("insufficient samples or mixed cohort IDs")
    phenotype_rows = _unique_rows(
        phenotypes, "sample_id", ("sample_id", "trait", "value", "unit"), config["max_samples"]
    )
    if set(phenotype_rows) != set(sample_ids):
        raise ValueError("genotype/phenotype/sample ID sets must match exactly")
    if any(
        row["trait"] != config["trait"] or row["unit"] != config["trait_unit"]
        for row in phenotype_rows.values()
    ):
        raise ValueError("mixed trait or phenotype unit")
    if config["trait_type"] == "binary":
        labels = [phenotype_rows[identifier]["value"] for identifier in sample_ids]
        if any(label not in ("0", "1") for label in labels) or len(set(labels)) < 2:
            raise ValueError("binary phenotype values must be literal 0/1 with both classes")
        y = np.array([float(label) for label in labels], dtype=float)
    else:
        y = np.array(
            [float(phenotype_rows[identifier]["value"]) for identifier in sample_ids],
            dtype=float,
        )
        if not np.isfinite(y).all() or len(np.unique(y)) < 3:
            raise ValueError("phenotype must contain finite, varying quantitative observations")
    phenotype_input = _observation_counts(phenotype_rows, sample_ids, config["phenotype_input"])
    variant_rows = _unique_rows(
        variants,
        "marker_id",
        ("marker_id", "chr", "pos", "ref", "alt", "assembly_id"),
        config["max_markers"],
    )
    reader = read_tsv(genotypes, ("sample_id",))
    first = next(reader, None)
    if first is None:
        raise ValueError("genotype matrix is empty")
    marker_ids = [column for column in first if column != "sample_id"]
    if set(marker_ids) != set(variant_rows) or not marker_ids:
        raise ValueError("genotype marker IDs disagree with the variant metadata")
    markers = [variant_rows[identifier] for identifier in marker_ids]
    if len(sample_ids) * len(marker_ids) > config["max_genotype_cells"]:
        raise ValueError("genotype matrix exceeds declared cell limit")
    loci = set()
    for marker in markers:
        if marker["assembly_id"] != bundle.assembly_id:
            raise ValueError("variant assembly mismatch")
        bundle.check_snp(marker["chr"], int(marker["pos"]), marker["ref"], marker["alt"])
        locus = (marker["chr"], int(marker["pos"]), marker["ref"], marker["alt"])
        if locus in loci:
            raise ValueError("duplicate variant identity")
        loci.add(locus)
    dosage = np.empty((len(sample_ids), len(marker_ids)), dtype=float)
    sample_index = {identifier: index for index, identifier in enumerate(sample_ids)}
    seen = set()
    calls = {"0": 0.0, "1": 1.0, "2": 2.0, "NA": float("nan")}
    for row in itertools.chain((first,), reader):
        identifier = row["sample_id"]
        if identifier in seen or identifier not in sample_index:
            raise ValueError("duplicate or unknown genotype sample ID")
        seen.add(identifier)
        try:
            dosage[sample_index[identifier]] = np.fromiter(
                (calls[row[marker]] for marker in marker_ids), dtype=float
            )
        except KeyError as exc:
            raise ValueError("genotype cells must be literal 0/1/2/NA ALT dosages") from exc
    if seen != set(sample_ids):
        raise ValueError("genotype sample IDs are missing")
    missing = np.isnan(dosage).mean(axis=1)
    if np.any(missing > config["max_sample_missing"]):
        raise ValueError("sample missingness exceeds the declared limit")
    covariates = [np.ones(len(sample_ids), dtype=float)]
    transform = {}
    for name in config["covariates"]:
        values = np.array([float(sample_rows[i][name]) for i in sample_ids], dtype=float)
        if not np.isfinite(values).all() or float(values.std()) == 0:
            raise ValueError("covariate is nonfinite or constant; supply numeric design columns")
        mean, scale = float(values.mean()), float(values.std())
        transform[name] = {"mean": mean, "scale": scale}
        covariates.append((values - mean) / scale)
    return IndividualInputs(
        sample_ids,
        markers,
        dosage,
        y,
        np.column_stack(covariates),
        [{"sample_id": i, "missing_fraction": float(missing[j])} for j, i in enumerate(sample_ids)],
        transform,
        phenotype_input,
    )


def _observation_counts(
    rows: dict[str, dict[str, str]], sample_ids: list[str], declared: dict[str, Any]
) -> dict[str, Any]:
    """Require per-line observation counts for means; refuse undeclared aggregated values."""
    first = rows[sample_ids[0]]
    if declared["observation_design"] != "line_mean":
        if "n_observations" in first and any(rows[i]["n_observations"] != "1" for i in sample_ids):
            raise ValueError(
                "phenotypes summarize several observations; declare observation_design ="
                " 'line_mean' with [phenotype_summary] provenance"
            )
        return dict(declared)
    if "n_observations" not in first:
        raise ValueError("line-mean phenotypes require an n_observations column")
    counts = []
    for identifier in sample_ids:
        text = rows[identifier]["n_observations"]
        if not text.isascii() or not text.isdigit() or int(text) < 1:
            raise ValueError("n_observations must be a positive integer per sample")
        counts.append(int(text))
    return {
        **declared,
        "n_observations_min": min(counts),
        "n_observations_max": max(counts),
        "n_observations_total": sum(counts),
        "equal_replication": min(counts) == max(counts),
    }
