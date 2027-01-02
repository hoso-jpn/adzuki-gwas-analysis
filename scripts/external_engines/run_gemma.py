"""Run GEMMA (GPL-3.0-or-later, external executable) on an engine-comparison request.

GEMMA re-estimates the variance ratio with every marker, so its p-values differ slightly from
an engine that fixes the ratio under the null model. Only the Python standard library is used:

    python scripts/external_engines/run_gemma.py REQUEST_DIR OUTPUT_DIR [--gemma PATH]
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import subprocess
import tempfile
from pathlib import Path

from common import read_request, write_engine_output

#: Keep every exported marker: QC was already applied by the run that is being checked.
NO_FILTER = ("-maf", "0", "-miss", "1", "-r2", "1", "-hwe", "0")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--gemma", default="gemma")
    args = parser.parse_args()
    request_dir = args.request_dir.resolve()
    request, markers, calls = read_request(request_dir)
    banner = subprocess.run([args.gemma], capture_output=True, text=True, check=False)
    found = re.search(r"GEMMA (\d[\w.\-]*)", banner.stdout + banner.stderr)
    if found is None:
        raise SystemExit("could not read the GEMMA version")
    chromosomes = [marker["chr"] for marker in markers]
    loco = request["kinship_mode"] == "loco"
    rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory() as temporary:
        work = Path(temporary)

        def write(name: str, keep: list[int]) -> str:
            # BIMBAM mean genotype: the first allele listed is the counted (ALT) allele.
            with (work / name).open("w", encoding="utf-8") as handle:
                for j in keep:
                    marker = markers[j]
                    fields = (f"m{j}", marker["alt"], marker["ref"], *calls[j])
                    handle.write(", ".join(fields) + "\n")
            return name

        def gemma(*options: str) -> None:
            command = [args.gemma, "-p", str(request_dir / "phenotype.txt"), *options, *NO_FILTER]
            result = subprocess.run(command, cwd=work, capture_output=True, text=True, check=False)
            if result.returncode:
                raise SystemExit(f"GEMMA failed: {result.stderr[-2000:] or result.stdout[-2000:]}")

        everything = list(range(len(markers)))
        for group in dict.fromkeys(chromosomes) if loco else (None,):
            tested = [j for j in everything if group is None or chromosomes[j] == group]
            background = [j for j in everything if group is None or chromosomes[j] != group]
            gemma("-g", write("background.txt", background), "-gk", "1", "-o", "kinship")
            gemma(
                *("-g", write("tested.txt", tested), "-k", "output/kinship.cXX.txt"),
                *("-c", str(request_dir / "covariates.tsv"), "-lmm", "1", "-o", "lmm"),
            )
            with (work / "output/lmm.assoc.txt").open(encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    estimates = [float(row[key]) for key in ("beta", "se", "p_wald")]
                    if estimates[2] == 0:
                        raise SystemExit("GEMMA p-value underflow; -log10(p) cannot be recovered")
                    # GEMMA prints nan where its per-marker optimization did not converge.
                    converged = all(math.isfinite(value) for value in estimates)
                    beta, se, pvalue = estimates
                    rows.append(
                        {
                            "marker_id": markers[int(row["rs"][1:])]["marker_id"],
                            "beta": beta if converged else "NA",
                            "se": se if converged else "NA",
                            "neg_log10_pvalue": -math.log10(pvalue) if converged else "NA",
                        }
                    )
    args.output_dir.mkdir(parents=True)
    write_engine_output(
        args.output_dir,
        request_dir,
        rows,
        {
            "engine": "GEMMA",
            "version": found.group(1),
            "license": "GPL-3.0-or-later",
            "covariance_strategy": "per_marker",
            "test": "Wald (REML)",
            "kinship_mode": request["kinship_mode"],
        },
    )


if __name__ == "__main__":
    main()
