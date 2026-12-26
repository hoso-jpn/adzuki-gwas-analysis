"""Synthetic checks of the experimental logistic GLMM score test (Issue #41).

Every dataset is simulated here with fixed seeds; no real phenotype or genotype is used.
"""

import unittest

import numpy as np
from scipy import optimize, special, stats

from crop_gwas_evidence.kinship import kinship_matrix
from crop_gwas_evidence.logistic_mixed_model import (
    fit_null_logistic,
    test_marker_logistic,
)


def structured_cohort(seed, *, n_per=80, m_background=200, m_null=300, log_or=0.0, fst=0.15):
    """Two subpopulations with a polygenic liability built from the background markers.

    Null markers share the subpopulation frequency differences but have no effect, so a test
    that ignores relatedness is confounded while a kinship-adjusted test should not be.
    """
    rng = np.random.default_rng(seed)
    m = m_background + m_null + 1
    p = rng.uniform(0.2, 0.8, m)
    a, b = p * (1 - fst) / fst, (1 - p) * (1 - fst) / fst
    frequencies = [np.clip(rng.beta(a, b), 0.05, 0.95) for _ in range(2)]
    genotype = np.vstack([rng.binomial(2, q, (n_per, m)) for q in frequencies]).astype(float)
    background, null, causal = (
        genotype[:, :m_background],
        genotype[:, m_background:-1],
        genotype[:, -1],
    )
    af = background.mean(axis=0) / 2
    kinship = kinship_matrix(background, af)
    standardized = (background - 2 * af) / np.sqrt(2 * af * (1 - af))
    polygenic = standardized @ rng.normal(0, np.sqrt(1 / m_background), m_background)
    eta = -0.3 + polygenic + log_or * (causal - causal.mean())
    y = rng.binomial(1, special.expit(eta)).astype(float)
    return y, np.ones((len(y), 1)), kinship, null, causal


def unadjusted_score_logp(y, null):
    """Intercept-only logistic score test ignoring relatedness (the confounded reference)."""
    mu = np.full(len(y), y.mean())
    w = mu * (1 - mu)
    projection = np.diag(w) - np.outer(w, w) / w.sum()
    score = null.T @ (y - mu)
    variance = np.einsum("ij,ij->j", null, projection @ null)
    return -np.log10(2 * stats.norm.sf(np.abs(score / np.sqrt(variance))))


class LogisticMixedModelTests(unittest.TestCase):
    def test_boundary_fit_equals_independent_logistic_regression_score_test(self):
        rng = np.random.default_rng(2)
        markers = rng.binomial(2, 0.4, (60, 40)).astype(float)
        kinship = kinship_matrix(markers, markers.mean(axis=0) / 2)
        x = rng.normal(size=60)
        y = rng.binomial(1, special.expit(0.5 * x)).astype(float)
        covariates = np.column_stack((np.ones(60), x))
        model = fit_null_logistic(y, covariates, kinship)
        self.assertTrue(model.boundary)
        self.assertEqual(model.tau, 0.0)

        def negative_loglik(coef):
            eta = covariates @ coef
            return float(np.sum(np.logaddexp(0, eta) - y * eta))

        mle = optimize.minimize(negative_loglik, np.zeros(2), method="BFGS", tol=1e-12).x
        np.testing.assert_allclose(model.alpha, mle, atol=1e-5)
        mu = special.expit(covariates @ mle)
        w = mu * (1 - mu)
        g = markers[:, 0]
        weighted = covariates * w[:, None]
        variance = g @ (w * g) - (g @ weighted) @ np.linalg.solve(
            covariates.T @ weighted, weighted.T @ g
        )
        score = g @ (y - mu)
        beta, se, logp = test_marker_logistic(model, g)
        self.assertAlmostEqual(beta, score / variance, places=5)
        self.assertAlmostEqual(se, 1 / np.sqrt(variance), places=5)
        self.assertAlmostEqual(logp, -np.log10(stats.chi2.sf(score**2 / variance, 1)), places=4)

    def test_interior_fit_is_a_reml_stationary_point_and_pql_fixed_point(self):
        y, covariates, kinship, null, _ = structured_cohort(0)
        model = fit_null_logistic(y, covariates, kinship)
        self.assertGreater(model.tau, 0)
        self.assertFalse(model.boundary)
        mu = y - model.residual
        w = mu * (1 - mu)
        sigma_inv = np.linalg.inv(np.diag(1 / w) + model.tau * kinship)
        sic = sigma_inv @ covariates
        projection = sigma_inv - sic @ np.linalg.solve(covariates.T @ sic, sic.T)
        np.testing.assert_allclose(model.projection, projection, atol=1e-8)
        eta = special.logit(mu)
        working = eta + (y - mu) / w
        # At the PQL fixed point P * working equals the response residual y - mu.
        np.testing.assert_allclose(projection @ working, model.residual, atol=1e-4)
        py = projection @ working
        reml_score = 0.5 * (py @ kinship @ py - np.sum(projection * kinship))
        self.assertLess(abs(reml_score), 1e-3 * np.sum(projection * kinship))
        g = null[:, 0]
        _, se, _ = test_marker_logistic(model, g)
        self.assertAlmostEqual(se, 1 / np.sqrt(g @ projection @ g), places=8)

    def test_type_one_error_is_controlled_under_population_structure(self):
        adjusted, unadjusted = [], []
        for seed in range(4):
            y, covariates, kinship, null, _ = structured_cohort(seed)
            model = fit_null_logistic(y, covariates, kinship)
            adjusted.extend(test_marker_logistic(model, null[:, j])[2] for j in range(300))
            unadjusted.extend(unadjusted_score_logp(y, null))
        adjusted_p = 10 ** -np.array(adjusted)
        unadjusted_p = 10 ** -np.array(unadjusted)
        # 1,200 null tests: binomial SD at alpha=0.05 is about 0.0063; allow about 4 SD.
        self.assertGreater(np.mean(adjusted_p < 0.05), 0.025)
        self.assertLess(np.mean(adjusted_p < 0.05), 0.075)
        self.assertLess(np.mean(adjusted_p < 0.01), 0.025)
        # The simulation is genuinely confounded: ignoring kinship inflates false positives.
        self.assertGreater(np.mean(unadjusted_p < 0.05), 0.10)

    def test_power_to_detect_a_planted_log_odds_effect(self):
        detected = 0
        for seed in range(10):
            y, covariates, kinship, _, causal = structured_cohort(
                5000 + seed, n_per=100, m_null=0, log_or=1.3
            )
            beta, _, logp = test_marker_logistic(fit_null_logistic(y, covariates, kinship), causal)
            self.assertGreater(beta, 0)
            detected += logp > 3
        # Power at p < 1e-3 estimated at about 0.83 over 150 replicates of this design.
        self.assertGreaterEqual(detected, 7)

    def test_invalid_binary_inputs_are_refused(self):
        y, covariates, kinship, null, _ = structured_cohort(1, m_null=2)
        with self.assertRaisesRegex(ValueError, "coded 0/1"):
            fit_null_logistic(np.where(y == 1, 2.0, 0.0), covariates, kinship)
        few = np.zeros_like(y)
        few[:5] = 1
        with self.assertRaisesRegex(ValueError, "cases and controls"):
            fit_null_logistic(few, covariates, kinship)
        with self.assertRaisesRegex(ValueError, "rank deficient"):
            fit_null_logistic(y, np.ones((len(y), 2)), kinship)
        model = fit_null_logistic(y, covariates, kinship)
        with self.assertRaisesRegex(ValueError, "collinear"):
            test_marker_logistic(model, np.ones(len(y)))


if __name__ == "__main__":
    unittest.main()
