"""Write one wholly synthetic cohort in the individual-GWAS input format.

It was used to choose and to re-check config/engine_comparison_criteria.json, and it made
tests/fixtures/engine_comparison. Nothing is derived from a real reference or population.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

BASES = "ACGT"
SPACING = 50
#: Shares of the standardized polygenic, single-marker and residual parts of the trait.
TRAITS = {
    "noise": (0.0, 0.0, 1.0),
    "weak": (0.0, 0.35, 1.0),
    "polygenic": (0.7, 0.0, 0.7),
    "major": (0.5, 0.8, 0.6),
    "fully_heritable": (1.0, 0.0, 0.0),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--samples", type=int, required=True)
    parser.add_argument("--markers-per-chromosome", type=int, required=True)
    parser.add_argument("--chromosomes", type=int, default=8)
    parser.add_argument("--trait", choices=TRAITS, required=True)
    parser.add_argument("--kinship-mode", choices=("global", "loco"), required=True)
    parser.add_argument("--n-pcs", type=int, default=0)
    parser.add_argument("--inbred", action="store_true")
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    n, per_chromosome = args.samples, args.markers_per_chromosome
    m = per_chromosome * args.chromosomes

    # Three groups with their own allele frequencies, and LD from copying the previous marker.
    group = rng.integers(0, 3, n)
    base = rng.uniform(0.08, 0.92, m)
    frequency = np.clip(base + rng.normal(0, 0.15, (3, m)), 0.02, 0.98)

    def haplotypes() -> np.ndarray:
        alleles = (rng.uniform(size=(n, m)) < frequency[group]).astype(int)
        for j in range(1, m):
            if j % per_chromosome:
                copied = rng.uniform(size=n) < 0.85
                alleles[copied, j] = alleles[copied, j - 1]
        return alleles

    first = haplotypes()
    dosage = 2 * first if args.inbred else first + haplotypes()
    if args.inbred:
        dosage[rng.uniform(size=dosage.shape) < 0.03] = 1
    spread = dosage.std(axis=0)
    standardized = (dosage - dosage.mean(axis=0)) / np.where(spread > 0, spread, 1)
    polygenic = standardized @ rng.normal(size=m)
    noise = rng.normal(size=n)
    shares = TRAITS[args.trait]
    value = (
        shares[0] * polygenic / polygenic.std()
        + shares[1] * standardized[:, m // 3]
        + shares[2] * noise
    )
    block = rng.normal(size=n)
    value = 100 + 12 * value + 3 * block
    missing = rng.uniform(size=dosage.shape) < 0.03

    args.output_dir.mkdir(parents=True)

    def write(name: str, text: str) -> None:
        (args.output_dir / name).write_text(text, encoding="utf-8")

    def digest(name: str) -> str:
        return hashlib.sha256((args.output_dir / name).read_bytes()).hexdigest()

    length = per_chromosome * SPACING + SPACING
    sequences = ["".join(rng.choice(list(BASES), length)) for _ in range(args.chromosomes)]
    fasta, index = "", ""
    for number, sequence in enumerate(sequences, 1):
        header = f">chr{number}\n"
        index += f"chr{number}\t{length}\t{len(fasta) + len(header)}\t{length}\t{length + 1}\n"
        fasta += header + sequence + "\n"
    write("reference.fasta", fasta)
    write("reference.fasta.fai", index)
    bundle = (
        'schema_version = 1\nreference = "Synthetic"\nassembly_id = "synthetic-v1"\n'
        'species = "synthetic plant"\nsource = "synthetic fixture"\nlicense = "CC0"\n'
        'data_scope = "synthetic"\ndataset_ids = ["synthetic_trait"]\n'
    )
    for role, name in (("fasta", "reference.fasta"), ("fai", "reference.fasta.fai")):
        bundle += (
            f'\n[{role}]\npath = "{name}"\nassembly_id = "synthetic-v1"\n'
            f'sha256 = "{digest(name)}"\n'
        )
    write("reference_bundle.toml", bundle)

    variants = ["marker_id\tchr\tpos\tref\talt\tassembly_id"]
    for j in range(m):
        chromosome, order = divmod(j, per_chromosome)
        position = order * SPACING + 10
        ref = sequences[chromosome][position - 1]
        alt = BASES[(BASES.index(ref) + 1) % 4]
        variants.append(f"m{j}\tchr{chromosome + 1}\t{position}\t{ref}\t{alt}\tsynthetic-v1")
    write("variants.tsv", "\n".join(variants) + "\n")
    genotypes = ["\t".join(["sample_id", *(f"m{j}" for j in range(m))])]
    for i in range(n):
        calls = ("NA" if missing[i, j] else str(dosage[i, j]) for j in range(m))
        genotypes.append("\t".join([f"s{i}", *calls]))
    write("genotypes.tsv", "\n".join(genotypes) + "\n")
    write(
        "phenotypes.tsv",
        "sample_id\ttrait\tvalue\tunit\n"
        + "".join(f"s{i}\tmass\t{value[i]:.6f}\tg\n" for i in range(n)),
    )
    write(
        "samples.tsv",
        "sample_id\tcohort_id\tblock\n"
        + "".join(f"s{i}\tsynthetic-cohort\t{block[i]:.6f}\n" for i in range(n)),
    )
    config = {
        "schema_version": 1,
        "dataset_id": "synthetic_trait",
        "cohort_id": "synthetic-cohort",
        "analysis_id": "engine-comparison",
        "reference": "Synthetic",
        "assembly_id": "synthetic-v1",
        "species": "synthetic plant",
        "trait": "mass",
        "trait_unit": "g",
        "trait_coding": "untransformed mass",
        "trait_type": "quantitative",
        "design_note": "synthetic one observation per sample; numeric block covariate",
        "genotype_encoding": "ALT_0_1_2",
        "data_scope": "synthetic",
        "data_use_confirmed": True,
        "permission_reference": "synthetic",
        "transfer_method": "generated locally",
        "retention_policy": "not applicable",
        "deletion_policy": "not applicable",
        "output_ownership": "synthetic fixture",
        "clustering_distance": 100,
        "covariates": ["block"],
        "n_pcs": args.n_pcs,
        "kinship_mode": args.kinship_mode,
    }
    write("run.toml", "".join(f"{key} = {json.dumps(item)}\n" for key, item in config.items()))


if __name__ == "__main__":
    main()
