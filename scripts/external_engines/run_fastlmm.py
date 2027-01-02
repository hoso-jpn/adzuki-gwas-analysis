# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["fastlmm==1.1.1"]
# ///
"""Run FaST-LMM (Apache-2.0) on an engine-comparison request.

FaST-LMM estimates the heritability once under the null model and keeps it for every marker,
which is the same estimator as ``numpy-scipy-null-reml-lmm-v1``. Use a separate environment:

    uv run --script scripts/external_engines/run_fastlmm.py REQUEST_DIR OUTPUT_DIR
"""

from __future__ import annotations

import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
from common import read_request, write_engine_output
from fastlmm.association import single_snp
from pysnptools.kernelreader import KernelData
from pysnptools.snpreader import SnpData


def main() -> None:
    request_dir, output_dir = Path(sys.argv[1]), Path(sys.argv[2])
    request, markers, calls = read_request(request_dir)
    dosage = np.array([[np.nan if c == "NA" else float(c) for c in row] for row in calls]).T
    dosage = np.where(np.isnan(dosage), np.nanmean(dosage, axis=0), dosage)
    phenotype = np.loadtxt(request_dir / "phenotype.txt", ndmin=1)
    covariates = np.loadtxt(request_dir / "covariates.tsv", ndmin=2)
    chromosome = np.array([marker["chr"] for marker in markers])
    names = [marker["marker_id"] for marker in markers]
    samples = [[str(i), str(i)] for i in range(len(phenotype))]
    centered = dosage - dosage.mean(axis=0)
    spread = dosage.std(axis=0)
    # FaST-LMM adds the intercept itself, so pass only the remaining columns.
    extra = covariates[:, 1:]
    covar = (
        SnpData(iid=samples, sid=[f"c{i}" for i in range(extra.shape[1])], val=extra)
        if extra.shape[1]
        else None
    )
    groups = list(dict.fromkeys(chromosome)) if request["kinship_mode"] == "loco" else [None]
    rows: list[dict[str, object]] = []
    for group in groups:
        background = centered if group is None else centered[:, chromosome != group]
        tested = np.flatnonzero((spread > 0) & ((chromosome == group) | (group is None)))
        position = np.column_stack((np.ones(len(tested)), np.zeros(len(tested)), tested + 1.0))
        table = single_snp(
            test_snps=SnpData(
                iid=samples, sid=[names[j] for j in tested], val=dosage[:, tested], pos=position
            ),
            pheno=SnpData(iid=samples, sid=["y"], val=phenotype[:, None]),
            covar=covar,
            K0=KernelData(iid=samples, val=background @ background.T),
            leave_out_one_chrom=False,
            count_A1=True,
        )
        scale = dict(zip((names[j] for j in tested), spread[tested], strict=True))
        # Weights refer to standardized dosage; dividing by the SD returns ALT-dosage units.
        rows += [
            {
                "marker_id": name,
                "beta": float(weight / scale[name]),
                "se": float(error / scale[name]),
                "neg_log10_pvalue": float(-np.log10(pvalue)),
            }
            for name, weight, error, pvalue in zip(
                table["SNP"], table["SnpWeight"], table["SnpWeightSE"], table["PValue"], strict=True
            )
        ]
    output_dir.mkdir(parents=True)
    write_engine_output(
        output_dir,
        request_dir,
        rows,
        {
            "engine": "FaST-LMM",
            "version": version("fastlmm"),
            "license": "Apache-2.0",
            "covariance_strategy": "null_fixed",
            "test": "two-sided t",
            "kinship_mode": request["kinship_mode"],
        },
    )


if __name__ == "__main__":
    main()
