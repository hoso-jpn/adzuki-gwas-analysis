"""Independent LOCO algebra and fail-closed statistical evidence contracts."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from adzuki_gwas_analysis.gwas_validation import (
    PROXIMAL_CAUSAL,
    SCENARIOS,
    _proximal_data,
    compare_results,
    simulate,
    wilson_interval,
)
from adzuki_gwas_analysis.kinship import kinship_for_chromosome
from adzuki_gwas_analysis.loader import compute_sha256
from adzuki_gwas_analysis.provenance import validate_provenance
from adzuki_gwas_analysis.tables import read_tsv, write_tsv


class LocoTests(unittest.TestCase):
    def test_excludes_whole_test_chromosome(self):
        g = np.array([[0, 1, 0, 2], [1, 2, 1, 1], [2, 0, 2, 0]], dtype=float)
        p = g.mean(axis=0) / 2
        k, count = kinship_for_chromosome(g, p, ["a", "a", "b", "c"], "a")
        centered = g[:, 2:] - g[:, 2:].mean(axis=0)
        np.testing.assert_allclose(k, centered @ centered.T / sum(2 * p[2:] * (1 - p[2:])))
        changed = g.copy()
        changed[:, :2] = 2 - changed[:, :2]
        k2, _ = kinship_for_chromosome(changed, changed.mean(axis=0) / 2, ["a", "a", "b", "c"], "a")
        np.testing.assert_allclose(k, k2)
        self.assertEqual(count, 2)

    def test_no_global_fallback(self):
        g = np.array([[0, 1], [1, 2], [2, 0]], dtype=float)
        with self.assertRaisesRegex(ValueError, "other chromosomes"):
            kinship_for_chromosome(g, g.mean(axis=0) / 2, ["a", "a"], "a")


class ProximalContaminationTests(unittest.TestCase):
    """The causal signal must sit in LD neighbours, not in the tested marker itself."""

    def test_signal_comes_from_ld_neighbours_and_other_chromosomes(self):
        rng = np.random.default_rng(7)
        for scenario in ("proximal_ld_null", "proximal_ld_effect"):
            dosage, chromosomes, signal, true_beta = _proximal_data(rng, 80, 30, scenario)
            target = [c == chromosomes[0] for c in chromosomes]
            self.assertNotIn(0, PROXIMAL_CAUSAL)
            self.assertTrue(all(target[j] for j in PROXIMAL_CAUSAL))
            for j in PROXIMAL_CAUSAL:
                self.assertGreater(np.corrcoef(dosage[:, 0], dosage[:, j])[0, 1], 0.5)
                self.assertLess(np.corrcoef(dosage[:, 0], dosage[:, j])[0, 1], 0.999)
            local = dosage[:, list(PROXIMAL_CAUSAL)].sum(axis=1)
            polygenic = signal - (0.75 * local if scenario == "proximal_ld_effect" else 0)
            other = dosage[:, [not t for t in target]]
            design = np.column_stack((np.ones(80), other))
            residual = polygenic - design @ np.linalg.lstsq(design, polygenic, rcond=None)[0]
            self.assertLess(float(np.abs(residual).max()), 1e-8)
            self.assertGreater(float(polygenic.std()), 0.1)
            self.assertEqual(true_beta, None if scenario == "proximal_ld_effect" else 0.0)

    def test_global_and_loco_are_reported_side_by_side_on_shared_phenotypes(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = dict(
                schema_version=1,
                seed=11,
                replicates=12,
                n_samples=48,
                n_markers=36,
                alpha=0.05,
                max_null_upper95=0.5,
                min_power_lower95=0.2,
                kinship_mode="global",
                scenarios=list(SCENARIOS),
            )
            (root / "plan.json").write_text(json.dumps(plan))
            simulate(root / "plan.json", root / "out")
            report = json.loads((root / "out/calibration.json").read_text())
            self.assertEqual(report["declared_kinship_mode"], "global")
            by_key = {(s["scenario"], s["kinship_mode"]): s for s in report["scenarios"]}
            self.assertEqual(set(by_key), {(s, m) for s in SCENARIOS for m in ("global", "loco")})
            self.assertEqual(
                {s["kinship_mode"] for s in report["scenarios"] if s["declared_mode"]}, {"global"}
            )
            effect_global = by_key["proximal_ld_effect", "global"]
            effect_loco = by_key["proximal_ld_effect", "loco"]
            # Proximal contamination: a global K containing the LD block absorbs the signal.
            self.assertGreater(
                effect_loco["mean_neg_log10_pvalue"], effect_global["mean_neg_log10_pvalue"]
            )
            self.assertIsNone(effect_loco["mean_effect_bias"])
            rows = list(read_tsv(root / "out/replicates.tsv"))
            self.assertEqual(len(rows), 2 * len(SCENARIOS) * 12)
            pairs = {(r["scenario"], r["replicate"], r["kinship_mode"]) for r in rows}
            self.assertEqual(len(pairs), len(rows))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_simulation_runs_all_prespecified_scenarios_without_certification(self):
        plan = dict(
            schema_version=1,
            seed=483,
            replicates=3,
            n_samples=16,
            n_markers=15,
            alpha=0.05,
            max_null_upper95=0.2,
            min_power_lower95=0.5,
            kinship_mode="loco",
            scenarios=list(SCENARIOS),
        )
        path = self.root / "plan.json"
        path.write_text(json.dumps(plan))
        output = self.root / "simulation"
        simulate(path, output)
        report = json.loads((output / "calibration.json").read_text())
        self.assertEqual(report["commercial_status"], "not_validated")
        self.assertEqual(len(report["scenarios"]), 2 * len(SCENARIOS))
        self.assertEqual(report["declared_kinship_mode"], "loco")
        self.assertFalse(report["simulation_criteria_met"])
        self.assertIsNotNone(validate_provenance(output, required=True))
        self.assertGreater(wilson_interval(0, 3)[1], 0.5)

    def comparison(self):
        columns = (
            "chr",
            "pos",
            "ref",
            "alt",
            "effect_allele",
            "other_allele",
            "beta",
            "se",
            "neg_log10_pvalue",
        )
        row = dict(zip(columns, ("a", 1, "A", "C", "C", "A", 0.2, 0.1, 1.4), strict=True))
        left, right = self.root / "left.tsv", self.root / "right.tsv"
        write_tsv(left, columns, [row])
        write_tsv(right, columns, [{**row, "beta": 0.20000001}])
        contract = dict(
            dataset_id="synthetic",
            assembly_id="v1",
            input_genotypes_sha256="a" * 64,
            input_phenotypes_sha256="b" * 64,
            covariates_sha256="c" * 64,
            model="quantitative-LMM",
            covariance_strategy="fixed-null-global",
            test="two-sided-t",
            effect_encoding="ALT_0_1_2",
            engine="internal",
            version="1",
            license="MIT",
            data_scope="synthetic",
        )
        plan = dict(
            schema_version=1,
            left_sha256=compute_sha256(left),
            right_sha256=compute_sha256(right),
            left_contract=contract,
            right_contract={**contract, "engine": "independent-fixture"},
            beta_atol=1e-7,
            se_atol=1e-7,
            logp_atol=1e-7,
        )
        path = self.root / "compare.json"
        path.write_text(json.dumps(plan))
        return left, right, path, plan

    def test_same_contract_comparison_and_alternate_test_are_distinct(self):
        left, right, path, plan = self.comparison()
        compare_results(left, right, path, self.root / "same")
        self.assertEqual(
            json.loads((self.root / "same/comparison.json").read_text())["status"], "passed"
        )
        plan["right_contract"]["test"] = "LRT"
        path.write_text(json.dumps(plan))
        compare_results(left, right, path, self.root / "different")
        result = json.loads((self.root / "different/comparison.json").read_text())
        self.assertEqual(result["status"], "not_comparable")
        self.assertEqual(result["commercial_status"], "not_validated")

    def test_modified_input_rejected_before_output(self):
        left, right, path, _ = self.comparison()
        right.write_text(right.read_text().replace("0.2", "0.8"))
        with self.assertRaisesRegex(ValueError, "predeclared plan"):
            compare_results(left, right, path, self.root / "bad")
        self.assertFalse((self.root / "bad").exists())

    def test_same_engine_different_version_is_not_independent_implementation(self):
        left, right, path, plan = self.comparison()
        plan["right_contract"].update(engine="INTERNAL", version="2")
        path.write_text(json.dumps(plan))
        compare_results(left, right, path, self.root / "same-engine")
        report = json.loads((self.root / "same-engine/comparison.json").read_text())
        self.assertFalse(report["independent_engine"])
        self.assertEqual(report["status"], "not_independent")

    def test_same_engine_disagreement_is_still_a_failure(self):
        left, right, path, plan = self.comparison()
        right.write_text(right.read_text().replace("0.20000001", "0.3"))
        plan["right_sha256"] = compute_sha256(right)
        plan["right_contract"].update(engine="INTERNAL", version="2")
        path.write_text(json.dumps(plan))
        compare_results(left, right, path, self.root / "same-engine-drift")
        report = json.loads((self.root / "same-engine-drift/comparison.json").read_text())
        self.assertEqual(report["status"], "failed")
