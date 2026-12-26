"""Logistic mixed-model score test for 0/1 traits (experimental, Issue #41).

The null model ``logit(mu) = C alpha + b``, ``b ~ N(0, tau K)`` is fitted once by penalized
quasi-likelihood (PQL) with average-information REML updates of ``tau``, following the GMMAT
formulation (Chen et al. 2016, AJHG 98:653). Each marker is then tested with the score
statistic ``T = g'(y - mu)`` and ``Var(T) = g' P g``, where ``P`` is the REML projection of
the working covariance ``Sigma = W^-1 + tau K``. ``P`` annihilates the covariates, so kinship,
PCs and covariates are all adjusted for without refitting per marker.

The p-value uses the 1-df chi-square (normal) approximation. It is not saddlepoint-corrected
(SAIGE), so strongly unbalanced case/control ratios with low minor-allele counts can inflate
type-I error. The reported effect ``T / Var(T)`` is the one-step log-odds approximation and its
SE is ``1 / sqrt(Var(T))``; neither is a per-marker maximum-likelihood estimate.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import linalg, special, stats

from crop_gwas_evidence.mixed_model import FloatArray

ENGINE = "numpy-scipy-pql-logistic-glmm-score-v1"
#: Fewer cases or controls than this makes the normal score approximation untrustworthy.
MIN_CLASS_COUNT = 10


@dataclass(frozen=True)
class LogisticNullModel:
    projection: FloatArray
    residual: FloatArray
    tau: float
    alpha: FloatArray
    iterations: int
    boundary: bool
    n_cases: int
    n_controls: int


def _validate(
    phenotype: FloatArray, covariates: FloatArray, kinship: FloatArray
) -> tuple[int, int]:
    n = len(phenotype)
    if (
        phenotype.ndim != 1
        or covariates.ndim != 2
        or kinship.shape != (n, n)
        or covariates.shape[0] != n
        or not all(np.isfinite(x).all() for x in (phenotype, covariates, kinship))
    ):
        raise ValueError("invalid/nonfinite GLMM inputs")
    if not np.isin(phenotype, (0.0, 1.0)).all():
        raise ValueError("binary phenotype must be coded 0/1")
    cases = int(phenotype.sum())
    controls = n - cases
    if min(cases, controls) < MIN_CLASS_COUNT:
        raise ValueError(f"binary trait requires at least {MIN_CLASS_COUNT} cases and controls")
    if not np.allclose(kinship, kinship.T, rtol=1e-10, atol=1e-12):
        raise ValueError("kinship is not symmetric")
    if float(np.linalg.eigvalsh(kinship).min()) < -1e-8:
        raise ValueError("kinship is not positive semidefinite")
    if np.linalg.matrix_rank(covariates) != covariates.shape[1]:
        raise ValueError("covariate design is rank deficient")
    if n - covariates.shape[1] - 1 < 2:
        raise ValueError("insufficient residual degrees of freedom")
    return cases, controls


def _logistic_glm(y: FloatArray, covariates: FloatArray, max_iter: int) -> FloatArray:
    """Fixed-effect IRLS start; raises on separation instead of returning infinite effects."""
    alpha = np.zeros(covariates.shape[1])
    for _ in range(max_iter):
        mu = special.expit(covariates @ alpha)
        weight = mu * (1 - mu)
        if float(weight.min()) < 1e-10:
            break
        information = covariates.T @ (covariates * weight[:, None])
        step = np.linalg.solve(information, covariates.T @ (y - mu))
        alpha = alpha + step
        if float(np.max(np.abs(step))) < 1e-10:
            return alpha
    raise ValueError("logistic null model did not converge (possible separation by covariates)")


def _projection(
    weight: FloatArray, tau: float, kinship: FloatArray, covariates: FloatArray
) -> tuple[FloatArray, FloatArray, FloatArray]:
    sigma = np.diag(1 / weight) + tau * kinship
    factor = linalg.cho_factor(sigma, lower=True)
    sigma_inv = linalg.cho_solve(factor, np.eye(len(weight)))
    sigma_inv = (sigma_inv + sigma_inv.T) / 2
    sic = sigma_inv @ covariates
    cov: FloatArray = np.linalg.inv(covariates.T @ sic).astype(np.float64)
    projection = sigma_inv - sic @ cov @ sic.T
    return (projection + projection.T) / 2, sigma_inv, cov


def fit_null_logistic(
    phenotype: FloatArray,
    covariates: FloatArray,
    kinship: FloatArray,
    *,
    tol: float = 1e-6,
    max_iter: int = 200,
) -> LogisticNullModel:
    cases, controls = _validate(phenotype, covariates, kinship)
    y = phenotype.astype(float)
    n = len(y)
    alpha = _logistic_glm(y, covariates, max_iter)
    eta = covariates @ alpha
    mu = special.expit(eta)
    working = eta + (y - mu) / (mu * (1 - mu))
    # Start tau from a fraction of the working-response variance, then one EM step (GMMAT).
    tau = float(np.var(working)) / 2
    for iteration in range(1, max_iter + 1):
        weight = mu * (1 - mu)
        if float(weight.min()) < 1e-10:
            raise ValueError("fitted probabilities reached 0/1; random effect is not identifiable")
        working = eta + (y - mu) / weight
        projection, _, _ = _projection(weight, tau, kinship, covariates)
        py = projection @ working
        kpy = kinship @ py
        score = 0.5 * (float(py @ kpy) - float(np.sum(projection * kinship)))
        if iteration == 1:
            new_tau = max(tau + 2 * tau**2 * score / n, 0.0)
        else:
            information = 0.5 * float(kpy @ projection @ kpy)
            if information <= 0:
                raise ValueError("average information is not positive")
            new_tau = max(tau + score / information, 0.0)
        _, sigma_inv, cov = _projection(weight, new_tau, kinship, covariates)
        new_alpha = cov @ covariates.T @ sigma_inv @ working
        random = new_tau * kinship @ sigma_inv @ (working - covariates @ new_alpha)
        eta = covariates @ new_alpha + random
        mu = special.expit(eta)
        converged = (
            abs(new_tau - tau) <= tol * (abs(tau) + tol)
            and float(np.max(np.abs(new_alpha - alpha) / (np.abs(alpha) + tol))) <= tol
        )
        tau, alpha = new_tau, new_alpha
        if converged and iteration > 1:
            break
    else:
        raise ValueError("logistic GLMM null fit did not converge")
    weight = mu * (1 - mu)
    projection, _, _ = _projection(weight, tau, kinship, covariates)
    return LogisticNullModel(
        projection=projection,
        residual=y - mu,
        tau=tau,
        alpha=alpha,
        iterations=iteration,
        boundary=tau == 0.0,
        n_cases=cases,
        n_controls=controls,
    )


def test_marker_logistic(
    model: LogisticNullModel, dosage: FloatArray
) -> tuple[float, float, float]:
    """Return one-step log-odds effect, its SE and -log10(1-df score-test p)."""
    if dosage.shape != model.residual.shape or not np.isfinite(dosage).all():
        raise ValueError("invalid marker dosage")
    variance = float(dosage @ model.projection @ dosage)
    if variance <= 1e-10 * max(float(dosage @ dosage), np.finfo(float).tiny):
        raise ValueError("marker is collinear with covariates")
    score = float(dosage @ model.residual)
    z = score / math.sqrt(variance)
    log_p = math.log(2) + float(stats.norm.logsf(abs(z)))
    if not math.isfinite(log_p):
        raise ValueError("association p-value tail cannot be represented reliably")
    return score / variance, 1 / math.sqrt(variance), max(0.0, -log_p / math.log(10))
