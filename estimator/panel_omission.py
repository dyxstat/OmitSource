"""Assignments for reference profiles and a sink at a given depth."""
import numpy as np

from .residual_factorization import fit_profiles


def proportions(counts):
    return counts / counts.sum(axis=1, keepdims=True)


def decomposition(profiles, target_profile, depth, penalty):
    # A positive gradient for every reference at zero implies an all-unknown fit.
    observed = target_profile > 0
    ratios = 1 + penalty / (depth * target_profile[observed])
    if np.all(np.einsum('jt,t->j', profiles[:, observed], ratios) < 1 - 1e-12):
        return np.r_[np.zeros(len(profiles)), 1.]
    return fit_profiles(profiles, target_profile, depth, penalty)
