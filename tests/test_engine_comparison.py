"""Committed output of real external engines on a synthetic cohort, plus fail-closed checks.

CI never runs the external engines: the fixture holds what FaST-LMM 1.1.1 and GEMMA 0.98.5
returned for these exact inputs (see tests/fixtures/engine_comparison/README.md).
"""

import json
import shutil
import tempfile
import unittest
from pathlib import Path

from crop_gwas_evidence.engine_comparison import evaluate, load_criteria, main, prepare
from crop_gwas_evidence.individual_gwas import run_individual_gwas
from crop_gwas_evidence.loader import compute_sha256
from crop_gwas_evidence.provenance import validate_provenance
from crop_gwas_evidence.tables import read_tsv, write_tsv

ROOT = Path(__file__).resolve().parent.parent
FIXTURE = ROOT / "tests/fixtures/engine_comparison"
COHORT = FIXTURE / "cohort"
CRITERIA = ROOT / "config/engine_comparison_criteria.json"
TABLES = {name: COHORT / f"{name}.tsv" for name in ("genotypes", "phenotypes", "samples")}
TABLES["variants"] = COHORT / "variants.tsv"


class EngineComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temporary = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temporary.cleanup)
        cls.shared = Path(temporary.name)
        for mode in ("global", "loco"):
            config = cls.shared / f"{mode}.toml"
            config.write_text(
                (COHORT / "run.toml")
                .read_text()
                .replace('kinship_mode = "global"', f'kinship_mode = "{mode}"')
            )
            run_individual_gwas(
                **TABLES,
                config_path=config,
                bundle_path=COHORT / "reference_bundle.toml",
                output_dir=cls.shared / mode / "run",
            )
            prepare(
                run_dir=cls.shared / mode / "run",
                **TABLES,
                output_dir=cls.shared / mode / "request",
            )

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def evaluate(self, engine_dir, mode="global", criteria=CRITERIA, name="out"):
        output = self.root / name
        evaluate(
            run_dir=self.shared / mode / "run",
            request_dir=self.shared / mode / "request",
            engine_dir=engine_dir,
            criteria_path=criteria,
            output_dir=output,
        )
        return json.loads((output / "engine_comparison.json").read_text())

    def altered(self, source, change):
        """Copy an engine directory, edit its rows and re-declare the results checksum."""
        target = self.root / "altered"
        shutil.copytree(FIXTURE / source, target)
        rows = change(list(read_tsv(target / "results.tsv")))
        write_tsv(target / "results.tsv", ("marker_id", "beta", "se", "neg_log10_pvalue"), rows)
        self.declare(target, results_sha256=compute_sha256(target / "results.tsv"))
        return target

    def declare(self, engine_dir, **values):
        path = engine_dir / "engine.json"
        path.write_text(json.dumps({**json.loads(path.read_text()), **values}))

    def test_same_estimator_matches_fastlmm_for_global_and_loco(self):
        for mode in ("global", "loco"):
            with self.subTest(mode=mode):
                report = self.evaluate(FIXTURE / f"fastlmm_{mode}", mode, name=mode)
                self.assertEqual(report["status"], "passed")
                self.assertLess(report["max_absolute_difference"]["neg_log10_pvalue"], 1e-5)
                self.assertEqual(report["n_markers_compared"], 120)
                self.assertEqual(report["commercial_status"], "not_validated")
                self.assertIsNotNone(validate_provenance(self.root / mode, required=True))

    def test_gemma_is_judged_by_concordance_not_by_equality(self):
        for mode in ("global", "loco"):
            with self.subTest(mode=mode):
                report = self.evaluate(FIXTURE / f"gemma_{mode}", mode, name=mode)
                self.assertEqual(report["status"], "concordant")
                self.assertGreater(report["strong_signals"], 0)
                # A different estimator: numerically distinct, and never stronger than GEMMA here.
                self.assertGreater(report["max_absolute_difference"]["neg_log10_pvalue"], 1e-3)
                self.assertEqual(report["commercial_status"], "not_validated")

    def test_wrong_kinship_is_detected(self):
        # LOCO estimates offered as the answer to a global-kinship request.
        target = self.root / "wrong"
        shutil.copytree(FIXTURE / "fastlmm_loco", target)
        request = self.shared / "global/request/request.json"
        self.declare(target, request_sha256=compute_sha256(request), kinship_mode="global")
        self.assertEqual(self.evaluate(target)["status"], "failed")

    def test_flipped_allele_or_weaker_external_signal_is_discordant(self):
        def flip(rows):
            return [{**row, "beta": -float(row["beta"])} for row in rows]

        def weaken(rows):
            return [
                {**row, "neg_log10_pvalue": 0.5 * float(row["neg_log10_pvalue"])} for row in rows
            ]

        for name, change, criterion in (
            ("flip", flip, "max_sign_disagreements_among_strong_signals"),
            ("weaken", weaken, "max_relative_neg_log10_pvalue_excess_among_strong_signals"),
        ):
            with self.subTest(name):
                engine = self.altered("gemma_loco", change)
                report = self.evaluate(engine, "loco", name=name)
                self.assertEqual(report["status"], "discordant")
                failed = {check["criterion"] for check in report["checks"] if not check["met"]}
                self.assertIn(criterion, failed)
                shutil.rmtree(engine)

    def test_unestimated_markers_are_counted_and_limited(self):
        def drop(count):
            return lambda rows: [
                {**row, **dict.fromkeys(("beta", "se", "neg_log10_pvalue"), "NA")}
                if index < count
                else row
                for index, row in enumerate(rows)
            ]

        engine = self.altered("gemma_loco", drop(1))
        report = self.evaluate(engine, "loco", name="one")
        self.assertEqual((report["status"], report["n_external_unestimated"]), ("concordant", 1))
        self.assertEqual(report["n_markers_compared"], 119)
        self.assertIsNotNone(report["max_own_neg_log10_pvalue_among_unestimated"])
        shutil.rmtree(engine)
        engine = self.altered("gemma_loco", drop(10))
        self.assertEqual(self.evaluate(engine, "loco", name="ten")["status"], "discordant")
        shutil.rmtree(engine)
        engine = self.altered("fastlmm_loco", drop(1))
        with self.assertRaisesRegex(ValueError, "did not estimate"):
            self.evaluate(engine, "loco", name="same-estimator")

    def test_no_strong_signal_is_inconclusive(self):
        criteria = json.loads(CRITERIA.read_text())
        criteria["per_marker"]["strong_signal_neg_log10_pvalue"] = 300
        path = self.root / "criteria.json"
        path.write_text(json.dumps(criteria))
        report = self.evaluate(FIXTURE / "gemma_loco", "loco", criteria=path)
        self.assertEqual(report["status"], "inconclusive")

    def test_incomplete_or_mismatched_external_evidence_is_refused_without_output(self):
        cases = (
            (lambda d: self.declare(d, request_sha256="0" * 64), "different request"),
            (lambda d: self.declare(d, kinship_mode="loco"), "kinship mode"),
            (lambda d: self.declare(d, covariance_strategy="guess"), "covariance_strategy"),
            (lambda d: self.declare(d, extra="x"), "engine.json"),
            (
                lambda d: self.declare(d, engine="numpy-scipy-null-reml-lmm-v1"),
                "against itself",
            ),
            (
                lambda d: (d / "results.tsv").write_text(
                    (d / "results.tsv").read_text().replace("\t1", "\t2", 1)
                ),
                "changed after",
            ),
        )
        for index, (change, message) in enumerate(cases):
            with self.subTest(message):
                target = self.root / f"case{index}"
                shutil.copytree(FIXTURE / "fastlmm_global", target)
                change(target)
                with self.assertRaisesRegex(ValueError, message):
                    self.evaluate(target, name=f"out{index}")
                self.assertFalse((self.root / f"out{index}").exists())
        for name, change, message in (
            ("missing", lambda rows: rows[1:], "lack 1 tested"),
            ("unknown", lambda rows: [*rows, {**rows[0], "marker_id": "zz"}], "not in the request"),
            ("invalid", lambda rows: [{**rows[0], "se": "0"}, *rows[1:]], "invalid beta/SE"),
        ):
            with self.subTest(name):
                engine = self.altered("fastlmm_global", change)
                with self.assertRaisesRegex(ValueError, message):
                    self.evaluate(engine, name=name)
                shutil.rmtree(engine)

    def test_request_must_come_from_the_same_run_and_inputs(self):
        with self.assertRaisesRegex(ValueError, "not prepared from this run"):
            evaluate(
                run_dir=self.shared / "loco/run",
                request_dir=self.shared / "global/request",
                engine_dir=FIXTURE / "fastlmm_loco",
                criteria_path=CRITERIA,
                output_dir=self.root / "mixed",
            )
        changed = self.root / "phenotypes.tsv"
        changed.write_text(TABLES["phenotypes"].read_text().replace("\t1", "\t2", 1))
        with self.assertRaisesRegex(ValueError, "not the files"):
            prepare(
                run_dir=self.shared / "global/run",
                **{**TABLES, "phenotypes": changed},
                output_dir=self.root / "request",
            )

    def test_request_holds_no_sample_identifiers_or_own_estimates(self):
        request = self.shared / "global/request"
        self.assertEqual(
            {path.name for path in request.iterdir()},
            {
                "analysis_run.json",
                "bundle_contract.json",
                "covariates.tsv",
                "dosage.tsv",
                "markers.tsv",
                "phenotype.txt",
                "request.json",
            },
        )
        for path in request.iterdir():
            self.assertNotIn("sample_id", path.read_text())

    def test_criteria_have_no_defaults(self):
        valid = json.loads(CRITERIA.read_text())
        load_criteria(CRITERIA)
        path = self.root / "criteria.json"
        for change in (
            lambda c: c["null_fixed"].pop("max_se_difference_in_phenotype_sd"),
            lambda c: c["per_marker"].update(top_n=2.5),
            lambda c: c["per_marker"].update(min_top_n_overlap_fraction=True),
            lambda c: c.update(basis=" "),
            lambda c: c.update(unknown=1),
            lambda c: c.update(schema_version=2),
        ):
            criteria = json.loads(json.dumps(valid))
            change(criteria)
            path.write_text(json.dumps(criteria))
            with self.subTest(criteria=criteria), self.assertRaises(ValueError):
                load_criteria(path)

    def test_command_line_reports_failure_without_traceback(self):
        arguments = ["evaluate", "--run-dir", str(self.shared / "loco/run")]
        for flag, value in (
            ("--request-dir", self.shared / "loco/request"),
            ("--engine-dir", FIXTURE / "fastlmm_loco"),
            ("--criteria-path", CRITERIA),
        ):
            arguments += [flag, str(value)]
        self.assertEqual(main([*arguments, "--output-dir", str(self.root / "cli")]), 0)
        with self.assertRaises(SystemExit) as caught:
            main(
                [
                    *arguments[:-1],
                    str(self.root / "absent.json"),
                    "--output-dir",
                    str(self.root / "x"),
                ]
            )
        self.assertEqual(caught.exception.code, 1)


if __name__ == "__main__":
    unittest.main()
