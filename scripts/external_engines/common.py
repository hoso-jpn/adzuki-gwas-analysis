"""Shared reading/writing for external-engine runners; does not import crop_gwas_evidence.

Keeping the package out of these scripts is deliberate: an external run must not reuse the
kinship, imputation or test code that it is supposed to check.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_request(directory: Path) -> tuple[dict, list[dict[str, str]], list[list[str]]]:
    request = json.loads((directory / "request.json").read_text(encoding="utf-8"))
    for name, digest in request["files_sha256"].items():
        if sha256(directory / name) != digest:
            raise SystemExit(f"{name} does not match request.json")
    with (directory / "markers.tsv").open(encoding="utf-8", newline="") as handle:
        markers = list(csv.DictReader(handle, delimiter="\t"))
    with (directory / "dosage.tsv").open(encoding="utf-8") as handle:
        dosage = [line.rstrip("\n").split("\t") for line in handle]
    if [row[0] for row in dosage] != [marker["marker_id"] for marker in markers]:
        raise SystemExit("dosage.tsv and markers.tsv disagree")
    return request, markers, [row[1:] for row in dosage]


def write_engine_output(
    directory: Path, request_dir: Path, rows: list[dict[str, object]], engine: dict[str, str]
) -> None:
    results = directory / "results.tsv"
    with results.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            ("marker_id", "beta", "se", "neg_log10_pvalue"),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    document = {
        "schema_version": 1,
        **engine,
        "request_sha256": sha256(request_dir / "request.json"),
        "results_sha256": sha256(results),
    }
    (directory / "engine.json").write_text(
        json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
