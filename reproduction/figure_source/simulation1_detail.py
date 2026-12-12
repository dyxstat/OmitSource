"""Score named-source recovery and mass balance in the specimen-matched mixtures."""
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent;D=HERE/'data'
OS='Family-count OmitSource'; NM='SourceID-NMF'; FE='Standard FEAST'; ST='SourceTracker'
METHODS=[OS,NM,FE,ST]
def matched():
    c=pd.read_csv(D/'source_fractions.csv.gz').query('simulation=="I" and method in @METHODS').copy()
    t=pd.read_csv(D/'target_scores.csv.gz').query('simulation=="I" and method in @METHODS').copy()
    assert len(c)==513*len(METHODS)*16 and not c.duplicated(['target','method','source']).any()
    np.testing.assert_allclose(c.groupby(['method','target']).estimate.sum(),1,rtol=0,atol=1e-6)
    assert (c.groupby(['target','source']).truth.nunique()==1).all()
    c=c[c.arm.isin(['one','five'])].copy()
    c['unknown']=c.source.str.lower().eq('unknown');assert c.unknown.sum()==243*2*len(METHODS)
    c['role']=np.select([c.unknown,c.truth==0],['unknown','unused'],default='contributing')
    c['bias']=100*(c.estimate-c.truth); c['ae']=abs(c.bias)
    c['tr']=100*c.truth;c['est']=100*c.estimate
    budget=c.groupby(['method','setting','panel','arm','target','role'],as_index=False).bias.sum().pivot(index=['method','setting','panel','arm','target'],columns='role',values='bias').reset_index()
    np.testing.assert_allclose(budget[['contributing','unknown','unused']].sum(1),0,atol=1e-5)
    scores=t.merge(budget,on=['method','setting','panel','arm','target'],validate='one_to_one')
    np.testing.assert_allclose(scores.unknown,scores.unknown_bias,atol=1e-7);np.testing.assert_allclose(scores.unused,scores.unused_pct,atol=1e-7)
    # Corresponding positive named sources have identical generating fractions in the paired donor arms.
    c['dose']=c.target.str.rsplit('_',n=1).str[-1].astype(int);w=c.pivot(index=['method','panel','dose','source'],columns='arm',values='truth')
    np.testing.assert_allclose(w.one,w.five,atol=1e-12)
    budget.groupby(['method','arm'],as_index=False)[['unknown','unused','contributing']].mean().to_csv(D/'sim1_mass_balance.csv',index=False)
    low=c[(c.role=='contributing')&(c.tr<10)].copy()
    low['bin']=pd.cut(low.tr,[0,1,2.5,5,7.5,10],right=False,labels=False)
    bins=low.groupby(['arm','method','bin'],as_index=False).agg(mean_true=('tr','mean'),mean_est=('est','mean'),mae=('ae','mean'),p10=('est',lambda s:s.quantile(.1)),p90=('est',lambda s:s.quantile(.9)),n=('est','size'))
    bins.to_csv(D/'sim1_small_source_bins.csv',index=False)
    # Within each recipe compare every low contributor to every unused source; a tie gets half credit.
    groups=[]
    for key,g in c.groupby(['method','setting','panel','arm','target']):
        lo=g[(g.role=='contributing')&(g.tr<10)].est.to_numpy()
        hi=g[g.role=='unused'].est.to_numpy()
        assert len(hi)==5 and len(lo)>0
        # Absolute tolerance is in percentage points and treats solver-scale numerical residue as a tie.
        diff=lo[:,None]-hi[None,:]; tol=1e-8
        rank=((diff>tol)+.5*(np.abs(diff)<=tol)).mean()
        groups.append((*key,rank))
    rank=pd.DataFrame(groups,columns=['method','setting','panel','arm','target','ordering'])
    setkeys=['method','arm','setting']
    setdetails=low.groupby(setkeys).ae.mean().rename('low_mae').to_frame().join(budget.groupby(setkeys).unused.mean()).join(rank.groupby(setkeys).ordering.mean())
    setdetails.to_csv(D/'sim1_named_by_set.csv')
    lows=low.groupby(['method','arm'],as_index=False).agg(low_mae=('ae','mean'),mean_true=('tr','mean'),mean_est=('est','mean'),nlow=('ae','size'))
    totals=budget.groupby(['method','arm'],as_index=False).unused.mean()
    lows=lows.merge(totals,on=['method','arm']).merge(rank.groupby(['method','arm'],as_index=False).ordering.mean(),on=['method','arm'])
    lows.to_csv(D/'sim1_named_recovery.csv',index=False)
    feat=['unknown_mae','whole_mae','js_distance','unused_pct']
    ss=t[t.arm.isin(['one','five'])].groupby(['method','arm','setting'],as_index=False)[feat].mean()
    ss.to_csv(D/'sim1_set_scores.csv',index=False)
    return lows
def write_tables(named):
    tables=HERE.parent/'tables'
    tables.mkdir(exist_ok=True)
    labels={OS:'OmitSource', NM:NM, FE:'FEAST', ST:ST}
    begin=lambda n:[r'\begin{tabular*}{\linewidth}{@{}l@{\extracolsep{\fill}}'+'r'*n+r'@{}}',r'\toprule']
    def write(fn,lines):
        (tables/fn).write_text('\n'.join(lines+[r'\bottomrule',r'\end{tabular*}'])+'\n')
    end=r' \\'
    n=named.set_index(['method','arm'])
    l=begin(4)+[r' & \multicolumn{2}{c}{Irrelevant sources (\%)} & \multicolumn{2}{c}{Low-abundance sources, MAE (pp)}'+end,r'\cmidrule(lr){2-3}\cmidrule(l){4-5}','Method & One & Five & One & Five'+end,r'\midrule']
    for m in METHODS:
        row=[labels[m]]
        for metric in ['unused','low_mae']:
            for arm in ['one','five']:
                row.append(f'{n.loc[(m,arm),metric]:.2f}')
        l.append(' & '.join(row)+end)
    write('specimen_named.tex',l)
if __name__=='__main__':
    named=matched()
    print(named.round(3).to_string(index=False))
    write_tables(named)
