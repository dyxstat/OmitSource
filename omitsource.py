"""Specimen-level OmitSource. Rows are specimens, columns are aligned taxa."""
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parent
CORE = BASE / 'estimator'
sys.path.insert(0, str(CORE))
from panel_omission import decomposition, proportions
from omission_matrix import unmix


def assignments(profiles, q, depth, penalty, labels, nsource):
    use = q > 0
    w = decomposition(profiles[:, use],q[use],depth,penalty)
    return np.r_[np.bincount(labels,weights=w[:-1],minlength=nsource),w[-1]]


def omission_response(profiles, labels, depth, penalty):
    k = labels.max()+1
    c = np.zeros(k+1)
    for j in range(k):
        other = labels != j
        training = profiles[other]
        held = profiles[~other]
        for q in held:
            c += assignments(training,q,depth,penalty,labels[other],k)/(k*len(held))
    return c


def predict(reference_counts, source_labels, target_counts, penalty):
    """Return ordered source names, corrected and initial fractions, and omission response."""
    x=np.asarray(reference_counts,dtype=float)
    if x.ndim!=2 or x.shape[1]==0 or not np.isfinite(x).all() or (x<0).any() or (x!=np.floor(x)).any() or (x.sum(axis=1)<=0).any():
        raise ValueError('Supply nonnegative specimen counts with positive depth for every specimen.')
    supplied=list(source_labels)
    if len(supplied)!=len(x) or any(s is None or not str(s).strip() or s=='Unknown' for s in supplied):
        raise ValueError('Supply a source label per specimen and reserve Unknown for the output.')
    names=list(dict.fromkeys(supplied))
    if len(names)<2:
        raise ValueError('Omission requires at least two named sources.')
    position={s:i for i,s in enumerate(names)}
    labels=np.array([position[s] for s in supplied])
    y = np.asarray(target_counts,dtype=float)
    if y.ndim!=1 or len(y)!=x.shape[1] or not np.isfinite(y).all() or (y<0).any() or (y!=np.floor(y)).any() or y.sum()<=0:
        raise ValueError('Supply one positive-depth target count vector aligned to the reference taxa.')
    if not np.isfinite(penalty) or penalty<=0:
        raise ValueError('The residual penalty must be positive.')
    p = proportions(x)
    n = y.sum()
    c = omission_response(p,labels,n,penalty)
    raw = assignments(p,y/n,n,penalty,labels,labels.max()+1)
    return names+['Unknown'],unmix(raw,c),raw,c
