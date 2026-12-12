"""Select the family-count OmitSource penalty from the visible reference specimens."""
import hashlib

import numpy as np

from omitsource import assignments, omission_response, proportions, unmix
from estimator.panel_omission import decomposition

# Candidate penalties used for reference-based selection in the manuscript.
GRID = (1, 10, 100, 1000)

TIE = 1e-10

def round_counts(q,depth):
    x=q*(depth/q.sum())
    y=np.floor(x).astype(np.int32)
    y[np.argsort(-(x-y),kind='stable')[:depth-y.sum()]]+=1
    return y

def specimen_folds(counts,labels,ids):
    k=len(np.unique(labels))
    assert np.array_equal(np.unique(labels),np.arange(k))
    depth=int(np.median(counts.sum(1)))
    p=proportions(counts)
    groups=[]
    for j in range(k):
        ix=sorted(np.flatnonzero(labels==j),key=lambda i:hashlib.sha256(str(ids[i]).encode()).digest())
        groups.append((ix[::2],ix[1::2]) if len(ix)>1 else (ix,ix))
    for s in range(2 if len(labels)>k else 1):
        fit_ix=np.concatenate([g[s] for g in groups])
        mock=np.mean([p[g[1-s]].mean(axis=0) for g in groups],axis=0)
        yield p[fit_ix],labels[fit_ix],round_counts(mock,depth)/depth,depth

def loss_direct(p,labels,mock,depth,lam):
    k=len(np.unique(labels))
    losses=[]
    for omit in range(k):
        retain=labels!=omit
        rr=p[retain]
        _,ll=np.unique(labels[retain],return_inverse=True)
        response=omission_response(rr[:,rr.any(0)],ll,depth,lam)
        apparent=assignments(rr,mock,depth,lam,ll,k-1)
        losses.append(100*np.mean(abs(unmix(apparent,response)-1/k)))
    return np.array(losses)

def response_columns(p,labels,depth,lam):
    # One row per outer omission. For each inner held-out specimen the full fit
    # excludes its label. Dropping another source with exactly zero assigned mass
    # preserves that optimum; refit whenever the dropped source carries mass.
    k=len(np.unique(labels))
    response=np.zeros((k,k+1))
    size=np.bincount(labels)
    for i,q in enumerate(p):
        h=labels[i];use=q>0
        l=labels[labels!=h]
        compact=p[labels!=h][:,use]
        obs=q[use]
        full=decomposition(compact,obs,depth,lam)
        base=np.r_[np.bincount(l,weights=full[:-1],minlength=k),full[-1]]
        w=1/((k-1)*size[h])
        for j in range(k):
            if j==h:continue
            if base[j]==0:
                response[j]+=w*base
            else:
                keep=l!=j
                new=decomposition(compact[keep],obs,depth,lam)
                response[j,:-1]+=w*np.bincount(l[keep],weights=new[:-1],minlength=k)
                response[j,-1]+=w*new[-1]
    np.testing.assert_allclose(response.sum(1),1,atol=1e-7,rtol=0)
    return response

def loss_fast(p,labels,mock,depth,lam):
    k=len(np.unique(labels)); response=response_columns(p,labels,depth,lam)
    losses=[]
    for j in range(k):
        keep=labels!=j
        active=np.arange(k+1)!=j
        raw=assignments(p[keep],mock,depth,lam,labels[keep],k)
        weights=unmix(raw[active],response[j,active])
        losses.append(100*np.abs(weights-1/k).mean())
    return np.array(losses)

def choose_lambda(counts,labels,ids,validate=False,*,candidates=GRID):
    folds=list(specimen_folds(counts,labels,ids))
    loss=[]; max_diff=0.
    for lam in candidates:
        byfold=[]
        for p,l,q,n in folds:
            fast=loss_fast(p,l,q,n,lam)
            if validate:
                direct=loss_direct(p,l,q,n,lam)
                max_diff=max(max_diff,float(np.max(abs(fast-direct))))
                np.testing.assert_allclose(fast,direct,atol=3e-4,rtol=0)
            byfold.append(fast)
        loss.append(byfold)
    loss=np.array(loss)
    curve=loss.mean(axis=(1,2))
    assert np.isfinite(curve).all()
    return candidates[np.flatnonzero(curve<=curve.min()+TIE)[0]],loss,max_diff
