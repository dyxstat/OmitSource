"""Add a missing-source column measured by withholding the named references."""
import numpy as np
from scipy.optimize import minimize_scalar

from direct_fit import counts
from residual_factorization import _fit_profiles, fit as raw_fit

NAME = "Reference-omission matrix"
SCALAR = "Omission recovery alone"


def missing_column(references, depth):
    """Expected label fractions when an empirical reference is treated as missing."""
    refs = np.asarray(references, dtype=float)
    p = refs / refs.sum(axis=1,keepdims=True)
    k = len(p)
    if k == 1:
        raise ValueError("At least two references are needed to measure confusion between sources.")
    column = np.zeros(k + 1)
    for j, q in enumerate(p):
        keep = np.arange(k) != j
        estimate = _fit_profiles(p[keep], q, depth*q, depth, 4., True)
        column[:-1][keep] += estimate[:-1]
        column[-1] += estimate[-1]
    return column / k


def simplex_projection(values, total):
    if total == 0:
        return np.zeros_like(values)
    ordered = np.sort(values)[::-1]
    thresholds = (np.cumsum(ordered) - total) / np.arange(1,len(values)+1)
    threshold = thresholds[np.flatnonzero(ordered > thresholds)[-1]]
    return np.maximum(values-threshold,0.)


def unmix(raw, missing):
    """Fit proportions to named unit columns and the measured missing column."""
    raw = np.asarray(raw, dtype=float)
    missing = np.asarray(missing, dtype=float)
    if missing[-1] <= 8*np.finfo(float).eps:
        raise ValueError("Reference omissions are indistinguishable from named sources.")
    recovered = raw[-1] / missing[-1]
    named = raw[:-1] - recovered*missing[:-1]
    if recovered <= 1. and np.all(named>=0):
        return np.r_[named,recovered]

    def named_for(unknown):
        return simplex_projection(raw[:-1] - unknown*missing[:-1], 1.-unknown)

    def loss(unknown):
        error = named_for(unknown) + unknown*missing[:-1] - raw[:-1]
        return np.dot(error,error) + (unknown*missing[-1] - raw[-1])**2

    fit = minimize_scalar(loss, bounds=(0.,1.), method="bounded", options={"xatol":1.e-12})
    if not fit.success:
        raise RuntimeError(fit.message)
    unknown = min([0.,fit.x,1.],key=loss)
    return np.r_[named_for(unknown),unknown]


def scalar_control(raw, missing):
    if missing[-1] <= 8*np.finfo(float).eps:
        raise ValueError("The unknown fraction is unidentified in the omission controls.")
    unknown = min(raw[-1] / missing[-1],1.)
    named = np.asarray(raw[:-1])
    if named.sum()==0.:
        return np.asarray(raw).copy()
    return np.r_[named*((1.-unknown)/named.sum()),unknown]


def fit(references, target):
    r,y = counts(references,target)
    raw = raw_fit(r,y,4.,per_taxon=True)
    return unmix(raw,missing_column(r,y.sum()))
