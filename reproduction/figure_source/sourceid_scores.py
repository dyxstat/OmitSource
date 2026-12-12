"""Score aligned source-fraction vectors and check both published-scale and base-2 JS metrics."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
NAMES={'Family-count OmitSource':'OmitSource','SourceID-NMF':'SourceID-NMF','Standard FEAST':'FEAST','SourceTracker':'SourceTracker'}
METHODS=['OmitSource','SourceID-NMF','FEAST','SourceTracker']
def source_rows():
    f=pd.read_csv(DATA/'source_fractions.csv.gz')
    f=f[f.simulation.eq('I') & f.arm.isin(['one','five']) & f.method.isin(NAMES)].copy()
    f['method']=f.method.map(NAMES)
    assert len(f)==2*243*len(METHODS)*16 and not f.duplicated(['target','method','source']).any()
    assert (f.groupby(['target','source']).truth.nunique()==1).all()
    f['dose']=f.target.str.rsplit('_',n=1).str[-1].astype(int)
    return f

