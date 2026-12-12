"""Select the omission matrix penalty using only labeled reference specimens."""
from dataclasses import dataclass
import numpy as np
from direct_fit import counts
from omission_matrix import unmix
from residual_factorization import FRACTION_PENALTIES, _fit_profiles

NAME = 'Panel-tuned reference-omission matrix'
GRID = FRACTION_PENALTIES


class UnidentifiedResponse(ValueError):
    """The omitted sources have no measurable unknown component."""


def observed_references(references, labels):
    r = np.asarray(references, dtype=float)
    if r.ndim != 2 or r.shape[0] < 2 or r.shape[1] == 0:
        raise ValueError('Supply at least two labeled reference specimens.')
    if not np.isfinite(r).all() or np.any(r < 0) or np.any(r != np.floor(r)) or np.any(r.sum(axis=1) == 0):
        raise ValueError('Each specimen needs nonnegative integer counts and positive depth.')
    labels = list(labels) if labels is not None else list(range(len(r)))
    if len(labels) != len(r) or any(value is None or not str(value).strip() or str(value)=='Unknown' for value in labels):
        raise ValueError('Provide a source label for each specimen and reserve Unknown for output.')
    names = list(dict.fromkeys(labels))
    if len(names) < 2:
        raise ValueError('At least two distinct source labels are required.')
    index = np.array([names.index(label) for label in labels])
    totals = np.zeros((len(names),r.shape[1]))
    np.add.at(totals,index,r)
    return r,index,totals


def proportions(r):
    return r/r.sum(axis=1,keepdims=True)


def decomposition(p, target_profile, depth, penalty):
    # At zero named mass, the gradient is 1 - sum(P_jt * (1 + lambda / y_t)).
    # A strictly positive gradient in every coordinate proves zero is optimal.
    use=target_profile>0
    ratios=1+penalty/(depth*target_profile[use])
    if np.all(np.einsum('jt,t->j',p[:,use],ratios)<1.-1e-12):
        return np.r_[np.zeros(len(p)),1.]
    return _fit_profiles(p,target_profile,depth*target_profile,depth,penalty,True)


def response(p,depth,penalty):
    k=len(p)
    if k==1:
        # Omitting the only remaining reference leaves no named labels.
        return np.array([0.,1.])
    column=np.zeros(k+1)
    for i in range(k):
        keep=np.arange(k)!=i
        apparent=decomposition(p[keep],p[i],depth,penalty)
        column[:-1][keep]+=apparent[:-1]
        column[-1]+=apparent[-1]
    column/=k
    if column[-1]<=8*np.finfo(float).eps:
        raise UnidentifiedResponse('Reference omissions have no identifiable unknown response.')
    return column


def predict_at_penalty(references,target,penalty,missing=None):
    r,y=counts(references,target)
    if len(r)<2 or not np.isfinite(penalty) or penalty<=0:
        raise ValueError('Prediction needs two source profiles and a positive penalty.')
    p=proportions(r)
    depth=y.sum()
    apparent=_fit_profiles(p,y/depth,y,depth,penalty,True)
    if missing is None:
        missing=response(p,depth,penalty)
    return unmix(apparent,missing)


@dataclass
class Fold:
    profiles: np.ndarray
    specimens: np.ndarray
    truth_index: int
    source: int
    known: bool


def validation_folds(r,index,totals):
    for source in range(len(totals)):
        specimens=r[index==source]
        if len(specimens)>1:
            for sample in specimens:
                train=totals.copy()
                train[source]-=sample
                yield Fold(proportions(train),sample[None,:],source,source,True)
        train=np.delete(totals,source,axis=0)
        yield Fold(proportions(train),specimens,len(train),source,False)


def fold_losses(fold,penalty):
    truth=np.zeros(len(fold.profiles)+1)
    truth[fold.truth_index]=1.
    columns={}
    losses=[]
    for y in fold.specimens:
        depth=y.sum()
        if depth not in columns:
            columns[depth]=response(fold.profiles,depth,penalty)
        raw=_fit_profiles(fold.profiles,y/depth,y,depth,penalty,True)
        weights=unmix(raw,columns[depth])
        losses.append(np.sum((weights-truth)**2))
    return losses


def tune(references,labels=None,grid=GRID):
    """Select on pure specimens only; no target argument is accepted."""
    r,index,totals=observed_references(references,labels)
    # Fold construction never needs taxa absent from all observed references.
    use=r.any(axis=0)
    r,totals=r[:,use],totals[:,use]
    size=np.bincount(index)
    penalties=sorted(set(float(v) for v in grid))
    if not penalties or not all(np.isfinite(v) and v>0 for v in penalties):
        raise ValueError('Provide a nonempty grid of finite positive penalties.')
    curves=[]
    folds=list(validation_folds(r,index,totals))
    for penalty in penalties:
        known=np.zeros(len(totals)); absent=np.zeros(len(totals))
        try:
            for fold in folds:
                loss=sum(fold_losses(fold,penalty))
                (known if fold.known else absent)[fold.source]+=loss
        except UnidentifiedResponse:
            curves.append(dict(penalty=penalty,known=None,absent=None,loss=None))
            continue
        repeat=size>1
        within=float(np.mean(known[repeat]/size[repeat])) if repeat.any() else None
        missing=float(np.mean(absent/size))
        loss=missing if within is None else (within+missing)/2
        curves.append(dict(penalty=penalty,known=within,absent=missing,loss=loss))
    valid=[row for row in curves if row['loss'] is not None]
    if not valid:
        raise UnidentifiedResponse('No penalty has an identifiable response in all validation folds.')
    best=min(row['loss'] for row in valid)
    ties=[row['penalty'] for row in valid if row['loss']<=best+1e-12]
    return dict(penalty=ties[0],tied=len(ties),known_sources=int((size>1).sum()),
                known_specimens=int(size[size>1].sum()),sources=len(size),specimens=len(r),curve=curves)
