"""Fixed-reference Poisson factorization with a nonnegative residual count matrix."""
import numpy as np
from scipy.optimize import minimize
from direct_fit import counts

NAME = 'Poisson residual factorization'
FRACTION_NAME = 'Taxon-fraction residual factorization'
PENALTIES = (0.0625, 0.125, 0.25, 0.5, 1., 2., 4.)
FRACTION_PENALTIES = tuple(2.**i for i in range(-1, 9))


def fit(references, target, penalty, *, per_taxon=False, return_allocation=False):
    """Return named and unknown fractions, optionally with assigned reads by taxon.

    References are source-by-taxon counts. The solver uses target-depth units
    internally. Setting per_taxon charges for residual intensity divided by
    the observed count of the taxon.
    """
    r, y = counts(references, target)
    if not np.isfinite(penalty) or penalty <= 0:
        raise ValueError('The residual penalty must be positive.')
    n = y.sum()
    q = y / n
    p = r / r.sum(axis=1, keepdims=True)
    return _fit_profiles(p, q, y, n, penalty, per_taxon, return_allocation)


def _fit_profiles(p, q, counts_at_depth, n, penalty, per_taxon, return_allocation=False):
    """Fit normalized profiles at depth n, including deterministic reference controls."""
    active = q > 0
    obs = q[active]
    profiles = p[:, active]
    residual_cost = 1. + penalty / counts_at_depth[active] if per_taxon else np.full_like(obs, 1. + penalty)
    floor = obs / residual_cost

    def objective(a):
        predicted = np.einsum('j,jt->t', a, profiles)
        extra = np.maximum(0., floor - predicted)
        fitted = predicted + extra
        # a.sum() includes predicted reads in taxa with zero observations.
        loss = a.sum() + np.dot(residual_cost, extra) - 1. - np.dot(obs, np.log(fitted / obs))
        gradient = 1. - np.einsum('jt,t->j', profiles, obs / fitted)
        return loss, gradient

    start = np.full(len(p), 0.5 / len(p))
    bounds = [(0., 1.)] * len(p)
    result = minimize(objective, start, jac=True, bounds=bounds, method='L-BFGS-B',
                      options={'ftol': 2e-15, 'gtol': 2e-9, 'maxiter': 1000, 'maxls': 80})

    def optimality(w):
        return np.max(np.abs(w - np.clip(w - objective(w)[1], 0., 1.)))

    if not result.success or optimality(result.x) > 2e-5:
        other = minimize(objective, result.x, jac=True, bounds=bounds, method='SLSQP',
                         options={'ftol': 1e-14, 'maxiter': 800})
        if optimality(other.x) < optimality(result.x):
            result = other
    if optimality(result.x) > 5e-5 or not np.isfinite(result.fun):
        raise RuntimeError('Poisson factorization did not meet the optimality tolerance.')
    fitted_sources = result.x[:, None] * profiles
    named_total = fitted_sources.sum(axis=0)
    residual = np.maximum(0., floor - named_total)
    allocation = np.vstack([fitted_sources, residual]) * (obs / (named_total + residual))
    weights = allocation.sum(axis=1)
    if return_allocation:
        reads = np.zeros((len(p) + 1, len(q)))
        reads[:, active] = allocation * n
        return weights, reads
    return weights
