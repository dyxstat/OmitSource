"""Family-count OmitSource. The inputs are already aggregated, aligned family counts."""
import numpy as np
from omitsource import predict
from reference_calibration import choose_lambda

def estimate(reference_counts, labels, specimen_ids, target_counts, *, penalty=None):
    r=np.asarray(reference_counts); y=np.asarray(target_counts)
    ids=list(specimen_ids); labs=list(labels)
    if (r.ndim!=2 or r.shape[1]==0 or not np.isfinite(r).all() or (r<0).any() or
        not np.equal(r,np.floor(r)).all() or (r.sum(axis=1)<=0).any()):
        raise ValueError('References must be positive-depth rows of nonnegative integer counts.')
    if (len(ids)!=len(r) or len(set(ids))!=len(ids) or len(labs)!=len(r) or
        any(x is None or not str(x).strip() for x in ids+labs) or 'Unknown' in labs):
        raise ValueError('Provide a unique ID and a nonempty source label for every reference.')
    names=list(dict.fromkeys(labs))
    if len(names)<2:raise ValueError('At least two source categories are needed.')
    mapping={k:j for j,k in enumerate(names)}; lc=np.array([mapping[k] for k in labs])
    losses=None
    if penalty is None:
        penalty,losses,_=choose_lambda(r,lc,ids)
    names,corrected,initial,column=predict(r,labs,y,penalty=penalty)
    return dict(labels=names,penalty=penalty,corrected=corrected,initial=initial,
                omission_response=column,calibration_losses=losses)
