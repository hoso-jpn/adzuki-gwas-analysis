# External engine fixture

`cohort/` is a wholly synthetic cohort (100 samples, 120 markers, 4 chromosomes). It was written by

```bash
python scripts/external_engines/make_synthetic_cohort.py tests/fixtures/engine_comparison/cohort \
  --seed 31 --samples 100 --markers-per-chromosome 30 --chromosomes 4 \
  --trait major --kinship-mode global
```

`fastlmm_*` and `gemma_*` are the unedited results of FaST-LMM 1.1.1 and GEMMA 0.98.5
(Ubuntu package `0.98.5+dfsg-2`) for that cohort, once with global and once with LOCO kinship.
They were made with the runners in `scripts/external_engines/` (see `docs/engine_comparison.md`).

`engine.json` is bound to the exact request by SHA-256. If the request format or the cohort
changes, run both external engines again; do not edit the checksums by hand.
No real reference sequence, genotype or phenotype is included.
