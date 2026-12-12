"""Fixed-reference Poisson factorization with a nonnegative residual count matrix."""
import numpy as np
from scipy.optimize import minimize

def fit_profiles(p, q, depth, penalty):
    """Fit normalized profiles at depth n, including deterministic reference controls."""
    active = q > 0
    obs = q[active]
    profiles = p[:, active]
    residual_cost = 1. + penalty / (depth * obs)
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
    return allocation.sum(axis=1)
