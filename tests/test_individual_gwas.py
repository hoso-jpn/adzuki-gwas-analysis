"""Synthetic individual data and independent regression checks; no real-cohort fixtures."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import stats

from crop_gwas_evidence.gwas_validation import compare_results
from crop_gwas_evidence.individual_gwas import run_individual_gwas
from crop_gwas_evidence.individual_inputs import load_config, load_individual_inputs
from crop_gwas_evidence.loader import compute_sha256
from crop_gwas_evidence.mixed_model import fit_null, test_marker
from crop_gwas_evidence.provenance import validate_provenance
from crop_gwas_evidence.reference import load_reference_bundle
from crop_gwas_evidence.tables import read_tsv, write_tsv
from tests.reference_support import write_bundle


class MixedModelTests(unittest.TestCase):
    def test_identity_kinship_matches_independent_ordinary_regression(self):
        rng = np.random.default_rng(913)
        x = rng.binomial(2, 0.3, 40).astype(float)
        y = 1.7 * x + rng.normal(size=40)
        model = fit_null(y, np.ones((40, 1)), np.eye(40))
        beta, se, logp = test_marker(model, x)
        expected = stats.linregress(x, y)
        self.assertAlmostEqual(beta, expected.slope, places=10)
        self.assertAlmostEqual(se, expected.stderr, places=10)
        self.assertAlmostEqual(logp, -np.log10(expected.pvalue), places=9)

    def test_covariance_weighted_test_matches_direct_gls(self):
        rng = np.random.default_rng(131)
        z = rng.normal(size=(32, 10))
        k = z @ z.T / 10
        c = np.column_stack((np.ones(32), rng.normal(size=32)))
        x, y = rng.normal(size=(2, 32))
        model = fit_null(y, c, k)
        beta, se, logp = test_marker(model, x)
        design = np.column_stack((c, x))
        inverse = np.linalg.inv(k + model.delta * np.eye(32))
        information_inverse = np.linalg.inv(design.T @ inverse @ design)
        coefficients = information_inverse @ design.T @ inverse @ y
        residual = y - design @ coefficients
        expected_se = np.sqrt((residual @ inverse @ residual) / 29 * information_inverse[-1, -1])
        self.assertAlmostEqual(beta, coefficients[-1], places=9)
        self.assertAlmostEqual(se, expected_se, places=9)
        self.assertAlmostEqual(logp, -np.log10(2 * stats.t.sf(abs(beta / se), 29)), places=9)

    def test_rank_deficiency_and_invalid_kinship_fail(self):
        with self.assertRaisesRegex(ValueError, "rank deficient"):
            fit_null(np.arange(8, dtype=float), np.ones((8, 2)), np.eye(8))
        with self.assertRaisesRegex(ValueError, "positive semidefinite"):
            fit_null(np.arange(8, dtype=float), np.ones((8, 1)), -np.eye(8))


class IndividualFixture(unittest.TestCase):
    """Synthetic 64-sample cohort shared by the end-to-end tests."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.bundle_path = write_bundle(self.root / "reference")
        self.bundle = load_reference_bundle(self.bundle_path)
        self.config_path = self.root / "run.toml"
        self.config_values = dict(
            schema_version=1,
            dataset_id="synthetic_trait",
            cohort_id="synthetic-cohort",
            analysis_id="synthetic-analysis",
            reference="Synthetic",
            assembly_id="synthetic-v1",
            species="synthetic plant",
            trait="mass",
            trait_unit="g",
            trait_coding="untransformed mass",
            trait_type="quantitative",
            design_note="synthetic one observation per sample",
            genotype_encoding="ALT_0_1_2",
            data_scope="synthetic",
            data_use_confirmed=True,
            permission_reference="synthetic",
            transfer_method="generated in temporary directory",
            retention_policy="test duration",
            deletion_policy="TemporaryDirectory cleanup",
            output_ownership="synthetic fixture",
            clustering_distance=10,
            covariates=["block_numeric"],
        )
        self.write_config()
        rng = np.random.default_rng(819)
        self.ids = ["001", "NA", *(f"sample-{i}" for i in range(62))]
        self.genotype = rng.binomial(2, 0.35, size=(64, 26)).astype(float)
        self.genotype[:, -1] = 0
        self.genotype[3, 2] = np.nan
        self.y = 3 * self.genotype[:, 0] + rng.normal(size=64)
        self.paths = {
            name: self.root / (name + ".tsv")
            for name in ("genotypes", "phenotypes", "samples", "variants")
        }
        markers = [f"m{i}" for i in range(26)]
        write_tsv(
            self.paths["genotypes"],
            ("sample_id", *markers),
            [
                {
                    "sample_id": identifier,
                    **{
                        marker: "NA" if np.isnan(self.genotype[i, j]) else int(self.genotype[i, j])
                        for j, marker in enumerate(markers)
                    },
                }
                for i, identifier in enumerate(self.ids)
            ],
        )
        write_tsv(
            self.paths["phenotypes"],
            ("sample_id", "trait", "value", "unit"),
            [
                {"sample_id": identifier, "trait": "mass", "value": self.y[i], "unit": "g"}
                for i, identifier in reversed(list(enumerate(self.ids)))
            ],
        )
        write_tsv(
            self.paths["samples"],
            ("sample_id", "cohort_id", "block_numeric"),
            [
                {"sample_id": identifier, "cohort_id": "synthetic-cohort", "block_numeric": i % 3}
                for i, identifier in enumerate(self.ids)
            ],
        )
        write_tsv(
            self.paths["variants"],
            ("marker_id", "chr", "pos", "ref", "alt", "assembly_id"),
            [
                {
                    "marker_id": marker,
                    "chr": "chrA",
                    "pos": i * 4 + 1,
                    "ref": "A",
                    "alt": "C",
                    "assembly_id": "synthetic-v1",
                }
                for i, marker in enumerate(markers)
            ],
        )

    def write_config(self, **overrides):
        values = {**self.config_values, **overrides}
        self.config_path.write_text("\n".join(f"{k} = {json.dumps(v)}" for k, v in values.items()))

    def load(self):
        return load_individual_inputs(
            **self.paths, bundle=self.bundle, config=load_config(self.config_path, self.bundle)
        )


class IndividualGWASTests(IndividualFixture):
    def test_identity_alignment_and_missing_dosage(self):
        data = self.load()
        self.assertEqual(data.sample_ids[:2], ["001", "NA"])
        np.testing.assert_array_equal(data.phenotype, self.y)
        self.assertTrue(np.isnan(data.dosage[3, 2]))

    def test_duplicate_missing_sample_and_mixed_units_fail(self):
        path = self.paths["phenotypes"]
        original = path.read_text()
        for malformed in (
            original + original.splitlines()[1] + "\n",
            "\n".join(original.splitlines()[:-1]) + "\n",
            original.replace("\tg\n", "\tkg\n", 1),
        ):
            with self.subTest():
                path.write_text(malformed)
                with self.assertRaises(ValueError):
                    self.load()
        path.write_text(original)

    def test_wrong_reference_dosage_and_memory_limit_fail(self):
        variants = self.paths["variants"]
        original = variants.read_text()
        variants.write_text(original.replace("synthetic-v1", "wrong-assembly", 1))
        with self.assertRaisesRegex(ValueError, "assembly"):
            self.load()
        variants.write_text(original)
        genotypes = self.paths["genotypes"]
        original = genotypes.read_text()
        genotypes.write_text(original.replace("\tNA\t", "\t-9\t", 1))
        with self.assertRaisesRegex(ValueError, "0/1/2/NA"):
            self.load()
        genotypes.write_text(original)
        self.write_config(max_genotype_cells=5)
        with self.assertRaisesRegex(ValueError, "cell limit"):
            self.load()

    def test_synthetic_e2e_qc_plots_accounting_and_reproducibility(self):
        outputs = [self.root / "run1", self.root / "run2"]
        for output in outputs:
            run_individual_gwas(
                **self.paths,
                bundle_path=self.bundle_path,
                config_path=self.config_path,
                output_dir=output,
            )
            self.assertIsNotNone(validate_provenance(output, required=True))
        self.assertEqual(
            (outputs[0] / "association_results.tsv").read_bytes(),
            (outputs[1] / "association_results.tsv").read_bytes(),
        )
        result = list(read_tsv(outputs[0] / "normalized_summary.tsv"))
        self.assertEqual(len(result), 25)
        lead = max(result, key=lambda row: float(row["neg_log10_pvalue"]))
        self.assertEqual(lead["pos"], "1")
        self.assertGreater(float(lead["beta"]), 0)
        self.assertEqual(lead["effect_allele"], "C")
        self.assertTrue(list(read_tsv(outputs[0] / "candidate_snps.tsv")))
        diag = json.loads((outputs[0] / "statistical_diagnostics.json").read_text())
        self.assertEqual((diag["n_input"], diag["n_tests"], diag["n_excluded"]), (26, 25, 1))
        self.assertEqual(diag["analysis_origin"], "individual_gwas")
        # Lambda GC of the t test: computed here from the p-values alone, and never applied to them.
        rows = list(read_tsv(outputs[0] / "association_results.tsv"))
        pvalues = np.array([float(row["pvalue"]) for row in rows])
        observed = float(np.median(stats.norm.isf(pvalues / 2) ** 2))
        self.assertAlmostEqual(
            diag["lambda_gc"].pop("value"), observed / float(stats.norm.isf(0.25) ** 2), places=10
        )
        self.assertEqual(
            diag["lambda_gc"],
            {
                "df": 1,
                "status": "diagnostic_only",
                "basis": "two-sided t-test p-values converted to 1-df chi-square values",
            },
        )
        t_values = np.array([float(r["effect"]) / float(r["standard_error"]) for r in rows])
        residual_df = json.loads((outputs[0] / "model.json").read_text())["residual_df"]
        np.testing.assert_allclose(pvalues, 2 * stats.t.sf(np.abs(t_values), residual_df))
        self.assertIn(
            "Individual-level quantitative GWAS was run",
            (outputs[0] / "analysis_report.md").read_text(),
        )
        self.assertTrue((outputs[0] / "manhattan.png").is_file())
        self.assertTrue((outputs[0] / "qq.png").is_file())
        # Feed the producer's real normalized artifact into the evidence consumer;
        # avoid a hand-written fixture silently drifting from the canonical columns.
        normalized = outputs[0] / "normalized_summary.tsv"
        contract = dict(
            dataset_id="synthetic_trait",
            assembly_id="synthetic-v1",
            input_genotypes_sha256=compute_sha256(self.paths["genotypes"]),
            input_phenotypes_sha256=compute_sha256(self.paths["phenotypes"]),
            covariates_sha256=compute_sha256(self.paths["samples"]),
            model="quantitative-LMM",
            covariance_strategy="fixed-null-global",
            test="two-sided-t",
            effect_encoding="ALT_0_1_2",
            engine="internal",
            version="1",
            license="MIT",
            data_scope="synthetic",
        )
        comparison_plan = self.root / "comparison.json"
        comparison_plan.write_text(
            json.dumps(
                dict(
                    schema_version=1,
                    left_sha256=compute_sha256(normalized),
                    right_sha256=compute_sha256(normalized),
                    left_contract=contract,
                    right_contract={**contract, "engine": "transport-fixture"},
                    beta_atol=0,
                    se_atol=0,
                    logp_atol=0,
                )
            )
        )
        compare_results(normalized, normalized, comparison_plan, self.root / "compared")
        self.assertEqual(
            json.loads((self.root / "compared/comparison.json").read_text())["n_variants"], 25
        )

    def test_pca_and_covariate_contract(self):
        self.write_config(n_pcs=2)
        output = self.root / "with-pcs"
        run_individual_gwas(
            **self.paths,
            bundle_path=self.bundle_path,
            config_path=self.config_path,
            output_dir=output,
        )
        self.assertEqual(len(list(read_tsv(output / "pc_scores.tsv"))), 64)
        model = json.loads((output / "model.json").read_text())
        self.assertEqual(model["n_pcs"], 2)
        self.assertIn("block_numeric", model["covariate_transform"])

    def test_loco_end_to_end_and_single_chromosome_refusal(self):
        self.write_config(kinship_mode="loco")
        with self.assertRaisesRegex(ValueError, "other chromosomes"):
            run_individual_gwas(
                **self.paths,
                bundle_path=self.bundle_path,
                config_path=self.config_path,
                output_dir=self.root / "invalid-loco",
            )
        fasta = self.bundle_path.parent / "reference.fasta"
        fai = self.bundle_path.parent / "reference.fasta.fai"
        old_fasta, old_fai = compute_sha256(fasta), compute_sha256(fai)
        original = fasta.read_bytes()
        fasta.write_bytes(original + original.replace(b">chrA", b">chrB", 1))
        fai.write_text(fai.read_text() + f"chrB\t320\t{len(original) + 6}\t40\t41\n")
        self.bundle_path.write_text(
            self.bundle_path.read_text()
            .replace(old_fasta, compute_sha256(fasta))
            .replace(old_fai, compute_sha256(fai))
        )
        variants = list(read_tsv(self.paths["variants"]))
        for index, row in enumerate(variants):
            if index % 2:
                row["chr"] = "chrB"
        write_tsv(self.paths["variants"], variants[0].keys(), variants)
        output = self.root / "loco"
        run_individual_gwas(
            **self.paths,
            bundle_path=self.bundle_path,
            config_path=self.config_path,
            output_dir=output,
        )
        result = json.loads((output / "model.json").read_text())
        self.assertIsNone(result["covariance_ratio"])
        self.assertEqual(len(result["loco_models"]), 2)
        self.assertEqual(result["commercial_validation"], "not_assessed")
        # Recompute every LOCO statistic from a K built by hand from the other chromosome only.
        data = load_individual_inputs(
            **self.paths,
            bundle=load_reference_bundle(self.bundle_path),
            config=load_config(self.config_path, load_reference_bundle(self.bundle_path)),
        )
        chroms = np.array([row["chr"] for row in variants])
        polymorphic = np.nanstd(data.dosage, axis=0) > 0
        observed = data.dosage[:, polymorphic]
        frequency = np.nanmean(observed, axis=0) / 2
        imputed = np.where(np.isnan(observed), 2 * frequency, observed)
        tested_chroms = chroms[polymorphic]
        associations = list(read_tsv(output / "association_results.tsv"))
        self.assertEqual(len(associations), imputed.shape[1])
        for chromosome in ("chrA", "chrB"):
            other = tested_chroms != chromosome
            centered = imputed[:, other] - 2 * frequency[other]
            k = centered @ centered.T / (2 * np.sum(frequency[other] * (1 - frequency[other])))
            model = fit_null(data.phenotype, data.covariates, k)
            for column in np.flatnonzero(~other):
                beta, se, _ = test_marker(model, imputed[:, column])
                row = associations[column]
                self.assertEqual(row["chr"], chromosome)
                self.assertAlmostEqual(float(row["effect"]), beta, places=9)
                self.assertAlmostEqual(float(row["standard_error"]), se, places=9)

    def test_unsupported_design_and_ploidy_are_not_silently_treated_as_diploid(self):
        for overrides in ({"ploidy": 4}, {"observation_design": "repeated_plots"}):
            self.write_config(**overrides)
            with self.assertRaisesRegex(ValueError, "supported scope"):
                self.load()


class LineMeanPhenotypeTests(IndividualFixture):
    """Issue #42: line means/BLUEs are accepted only with declared method and provenance."""

    SUMMARY = dict(
        averaging_method="blue",
        summary_model="value ~ line + environment + environment:block; line fixed",
        software="synthetic stage-1 fixture",
        source_reference="synthetic per-plot table",
        source_sha256="a" * 64,
        environments=["env-1", "env-2"],
    )

    def write_line_mean(self, summary=None, **overrides):
        self.write_config(observation_design="line_mean", **overrides)
        if summary is not None:
            table = "\n".join(f"{k} = {json.dumps(v)}" for k, v in summary.items())
            with self.config_path.open("a") as handle:
                handle.write("\n\n[phenotype_summary]\n" + table + "\n")

    def write_counts(self, counts):
        rows = list(read_tsv(self.paths["phenotypes"]))
        for row, count in zip(rows, counts, strict=True):
            row["n_observations"] = count
        write_tsv(self.paths["phenotypes"], (*rows[0].keys(),), rows)

    def test_line_mean_with_provenance_is_recorded_in_outputs(self):
        self.write_line_mean(self.SUMMARY)
        self.write_counts([4] * 60 + [3] * 4)
        output = self.root / "line-mean"
        run_individual_gwas(
            **self.paths,
            bundle_path=self.bundle_path,
            config_path=self.config_path,
            output_dir=output,
        )
        model = json.loads((output / "model.json").read_text())
        recorded = model["phenotype_input"]
        self.assertEqual(recorded["observation_design"], "line_mean")
        for key, value in self.SUMMARY.items():
            self.assertEqual(recorded[key], value)
        self.assertEqual(recorded["n_environments"], 2)
        self.assertEqual((recorded["n_observations_min"], recorded["n_observations_max"]), (3, 4))
        self.assertEqual(recorded["n_observations_total"], 252)
        self.assertFalse(recorded["equal_replication"])
        self.assertTrue(any("line mean/BLUE" in w for w in model["warnings"]))
        self.assertTrue(any("unequal n_observations" in w for w in model["warnings"]))
        run = json.loads((output / "analysis_run.json").read_text())
        self.assertEqual(run["parameters"]["phenotype_input"], recorded)
        self.assertIsNotNone(validate_provenance(output, required=True))

    def test_single_observation_design_is_recorded_explicitly(self):
        self.assertEqual(
            self.load().phenotype_input, {"observation_design": "one_observation_per_sample"}
        )

    def test_line_mean_without_provenance_is_rejected(self):
        self.write_counts([2] * 64)
        self.write_line_mean(None)
        with self.assertRaisesRegex(ValueError, "provenance table"):
            self.load()
        for key in self.SUMMARY:
            with self.subTest(missing=key):
                self.write_line_mean({k: v for k, v in self.SUMMARY.items() if k != key})
                with self.assertRaisesRegex(ValueError, "exactly"):
                    self.load()
        invalid = (
            ({"averaging_method": "blup"}, "averaging_method"),
            ({"summary_model": ""}, "summary_model"),
            ({"source_reference": "two\nlines"}, "source_reference"),
            ({"source_sha256": "A" * 64}, "source_sha256"),
            ({"source_sha256": "abc"}, "source_sha256"),
            ({"environments": []}, "environments"),
            ({"environments": ["env-1", "env-1"]}, "environments"),
        )
        for change, message in invalid:
            with self.subTest(change=change):
                self.write_line_mean({**self.SUMMARY, **change})
                with self.assertRaisesRegex(ValueError, message):
                    self.load()

    def test_line_mean_requires_positive_observation_counts(self):
        self.write_line_mean(self.SUMMARY)
        with self.assertRaisesRegex(ValueError, "n_observations column"):
            self.load()
        for bad in ("0", "-1", "1.5", "NA"):
            with self.subTest(bad=bad):
                self.write_counts([bad] + ["2"] * 63)
                with self.assertRaisesRegex(ValueError, "positive integer"):
                    self.load()

    def test_aggregated_values_are_not_taken_as_single_observations(self):
        self.write_counts([1] * 63 + [3])
        with self.assertRaisesRegex(ValueError, "declare observation_design"):
            self.load()
        self.write_counts([1] * 64)
        self.assertEqual(
            self.load().phenotype_input["observation_design"], "one_observation_per_sample"
        )
        self.write_config()
        with self.config_path.open("a") as handle:
            handle.write('\n\n[phenotype_summary]\naveraging_method = "blue"\n')
        with self.assertRaisesRegex(ValueError, "requires observation_design"):
            self.load()


class BinaryTraitTests(IndividualFixture):
    """Issue #41: 0/1 traits run only through the explicitly named logistic GLMM engine."""

    def setUp(self):
        super().setUp()
        rng = np.random.default_rng(4101)
        liability = 1.5 * (self.genotype[:, 0] - self.genotype[:, 0].mean())
        self.binary = rng.binomial(1, 1 / (1 + np.exp(-liability)))
        write_tsv(
            self.paths["phenotypes"],
            ("sample_id", "trait", "value", "unit"),
            [
                {"sample_id": i, "trait": "coat", "value": int(v), "unit": "class"}
                for i, v in zip(self.ids, self.binary, strict=True)
            ],
        )
        self.binary_config = dict(
            trait="coat",
            trait_unit="class",
            trait_coding="1 = mottled, 0 = red",
            trait_type="binary",
            binary_method="pql_logistic_glmm_score",
        )

    def test_binary_trait_end_to_end_records_experimental_engine(self):
        self.write_config(**self.binary_config)
        output = self.root / "binary"
        run_individual_gwas(
            **self.paths,
            bundle_path=self.bundle_path,
            config_path=self.config_path,
            output_dir=output,
        )
        self.assertIsNotNone(validate_provenance(output, required=True))
        model = json.loads((output / "model.json").read_text())
        self.assertEqual(model["engine"], "numpy-scipy-pql-logistic-glmm-score-v1")
        self.assertEqual(model["status"], "experimental")
        self.assertEqual(model["n_cases"] + model["n_controls"], 64)
        self.assertEqual(model["n_cases"], int(self.binary.sum()))
        self.assertTrue(any("saddlepoint" in w for w in model["warnings"]))
        result = list(read_tsv(output / "normalized_summary.tsv"))
        lead = max(result, key=lambda row: float(row["neg_log10_pvalue"]))
        self.assertEqual(lead["pos"], "1")
        self.assertGreater(float(lead["beta"]), 0)
        diag = json.loads((output / "statistical_diagnostics.json").read_text())
        self.assertEqual(diag["family"]["test"], "PQL_logistic_GLMM_score")
        self.assertEqual(diag["lambda_gc"]["status"], "diagnostic_only")
        report = (output / "analysis_report.md").read_text()
        self.assertIn("binary-trait GWAS", report)
        self.assertNotIn("quantitative GWAS", report)

    def test_binary_trait_requires_explicit_method_and_literal_coding(self):
        without_flag = {k: v for k, v in self.binary_config.items() if k != "binary_method"}
        self.write_config(**without_flag)
        with self.assertRaisesRegex(ValueError, "binary_method"):
            self.load()
        self.write_config(binary_method="pql_logistic_glmm_score")
        with self.assertRaisesRegex(ValueError, "only to trait_type"):
            self.load()
        self.write_config(**{**self.binary_config, "trait_type": "ordinal"})
        with self.assertRaisesRegex(ValueError, "trait_type"):
            self.load()
        self.write_config(**self.binary_config)
        path = self.paths["phenotypes"]
        original = path.read_text()
        for bad in ("\t1.0\tclass", "\t2\tclass", "\tTRUE\tclass"):
            with self.subTest(bad=bad):
                path.write_text(original.replace("\t1\tclass", bad, 1))
                with self.assertRaisesRegex(ValueError, "literal 0/1"):
                    self.load()
        path.write_text(original)
        self.assertEqual(set(self.load().phenotype.tolist()), {0.0, 1.0})

    def test_binary_trait_rejects_line_mean_phenotypes(self):
        """A 0/1 class cannot be a line mean/BLUE; refuse the combination before loading data."""
        self.write_config(**self.binary_config, observation_design="line_mean")
        table = "\n".join(
            f"{k} = {json.dumps(v)}" for k, v in LineMeanPhenotypeTests.SUMMARY.items()
        )
        with self.config_path.open("a") as handle:
            handle.write("\n\n[phenotype_summary]\n" + table + "\n")
        with self.assertRaisesRegex(ValueError, "one 0/1 observation per sample"):
            self.load()
        self.write_config(**self.binary_config)
        with self.config_path.open("a") as handle:
            handle.write("\n\n[phenotype_summary]\n" + table + "\n")
        with self.assertRaisesRegex(ValueError, "requires observation_design"):
            self.load()
