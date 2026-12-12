"""Generate LaTeX numerical tables and check the scoring against the source fractions."""
from pathlib import Path
import numpy as np
import pandas as pd
from make_figures import D,HERE,s,ref,habitat_report,OS,NM,ST,FE,sweep,get,methods
out=HERE.parent/'tables';out.mkdir(exist_ok=True)
pp={OS:'OmitSource',NM:NM,FE:'FEAST',ST:ST,'Previous grid':'Earlier penalty grid'}
def row(c):
 return ' & '.join(f'{x:.2f}' if isinstance(x,(float,np.floating)) else str(x) for x in c)+r' \\'
def write(name,heads,rows,group_headers=None):
 n=len(heads)
 groups = row(group_headers) + '\n' if group_headers else ''
 (out/(name+'.tex')).write_text('\\begin{tabular*}{\\linewidth}{@{}l@{\\extracolsep{\\fill}}'+'r'*(n-1)+'@{}}\n\\toprule\n'+groups+row(heads)+'\n\\midrule\n'+'\n'.join(row(r) if isinstance(r,list) else r for r in rows)+'\n\\bottomrule\n\\end{tabular*}\n')
def sim_stats(data,arms):
 a=[]
 for m in [OS,NM,FE,ST]:
  z=data[data.method==m].groupby('arm')[['unknown_mae','whole_mae']].mean()
  a.append([pp[m]]+[v for arm in arms for v in z.loc[arm].tolist()])
 return a
def contrasts(data,m,x,arm):
 z=data.query('arm==@arm').groupby(['unit','method'])[x].mean().unstack()
 d=z[m]-z[OS];t={7:2.446911851145,9:2.306004135204}[len(d)]
 return [d.mean(),d.mean()-t*d.sem(),d.mean()+t*d.sem(),f'{sum(d>0)}/{len(d)}']
def verify():
 for filename,sc in [('source_fractions.csv.gz',s),('simulation_II_v1_reference_source_fractions.csv.gz',get('simulation_II_v1_reference_target_scores.csv.gz'))]:
  z=get(filename);k=['panel','arm','target','method'];g=z.groupby(k)
  for t in ['truth','estimate']:
   np.testing.assert_allclose(g[t].sum(),1,atol=1e-7);assert z[t].min()>=-1e-8
  w=z.assign(ae=100*(z.truth-z.estimate).abs()).groupby(k).ae.mean()
  q=sc.set_index(k);np.testing.assert_allclose(q.loc[w.index,'whole_mae'],w,atol=1e-7)
  un=z[z.component==g.component.transform('max')].set_index(k)
  np.testing.assert_allclose(q.loc[un.index,'unknown_mae'],100*(un.estimate-un.truth).abs(),atol=1e-7)
 assert len(ref.query("simulation=='I' and method==@OS"))==513
 assert len(ref.query("simulation=='II' and method==@OS"))==420
 a=get('source_fractions.csv')
 assert not a.duplicated(['panel','bottle','method','source']).any()
 for field in ['estimate_pct','true_pct']:
  np.testing.assert_allclose(a.groupby(['bottle','panel','method'])[field].sum(),100,atol=2e-6)
 bottle_scores = get('results_31_bottles.csv').set_index('bottle')
 errors = a.assign(ae=(a.estimate_pct-a.true_pct).abs())
 for (panel, method), group in errors.groupby(['panel','method']):
  per_bottle = group.groupby('bottle').ae.mean()
  reported = bottle_scores.loc[per_bottle.index, f'{panel} | whole_MAE_pp | {method}']
  np.testing.assert_allclose(per_bottle, reported, atol=1e-6)
 n=get('omitsource_fits.csv').query('primary').groupby(['collection','id'])
 for col in ['fraction','initial','omission_response']:np.testing.assert_allclose(n[col].sum(),1,atol=1e-7)
def observational_tables():
    estimates = get('all_source_estimates.csv')
    methods = ['OmitSource', 'SourceID-NMF', 'FEAST', 'SourceTracker']
    evidence = get('indoor_abundance_checks.csv').set_index('target')
    indoor = estimates.query("dataset == 'indoor' and origin == 'Refit'")
    order = ['Keyboard 2', 'Counter 3', 'Handle 6', 'Counter 2', 'Incubator 1', 'Chair AZ 2']
    for source, field, name, title in [('Skin','skin_families_pct','indoor_skin','Family sum'),
                                       ('Unknown','lower_bound_pct','indoor_unknown','Lower bound')]:
        matrix = 100 * indoor[indoor.source == source].pivot(index='sample', columns='method', values='fraction')
        rows = [[sample, f'{evidence.at[sample, field]:.3f}', *matrix.loc[sample, methods]] for sample in order]
        write(name, ['Swab', title, *methods], rows)


def main():
 verify()
 observational_tables()
 a=ref.query("simulation=='I'"); b=habitat_report
 write('specimen',['Method','Zero U','Zero W','One U','One W','Five U','Five W'],sim_stats(a,['control','one','five']))
 rows=[]
 for arm in ['one','five']:
  for x,title in [('unknown_mae','unknown'),('whole_mae','whole mixture')]:
   rows.append([arm.title()+', '+title]+contrasts(a,NM,x,arm))
 for arm in ['complete','hidden']:
  for x,title in [('unknown_mae','unknown'),('whole_mae','whole mixture')]:
   rows.append([{'complete':'Full','hidden':'Omit'}[arm]+', '+title]+contrasts(b,FE,x,arm))
 write('contrasts',['Condition and endpoint','Difference','Lower 95\\%','Upper 95\\%','Units favouring OmitSource'],rows)
 rows=[]
 for m in [OS,NM,FE,ST]:
  name=pp[m]
  z=b
  v=z[z.method==m].groupby('arm')[['unknown_mae','whole_mae']].mean()
  w=z[z.method==m].pivot(index=['target','setting'],columns='arm',values='estimated_unknown')
  v2=z.query("method==@m and arm=='hidden'").set_index(['target','setting'])
  delta=w.hidden-w.complete
  rows.append([name,*v.loc['complete'].tolist(),*v.loc['hidden'].tolist(),delta.mean(),(delta-v2.true_unknown).abs().mean()])
 write('habitat',['Method','Full U','Full W','Omit U','Omit W','$\\Delta U$','$\\Delta$ MAE'],rows)
 coverage_means=b.groupby(['arm','method','setting']).unknown_mae.mean().unstack('setting')
 coverages=list(range(1,11))
 rows=[]
 for condition, title in [('complete','All contributing habitats represented'),
                          ('hidden','One contributing habitat withheld')]:
  if rows:
   rows.append(r'\addlinespace')
  rows.append(r'\multicolumn{11}{@{}l}{\emph{' + title + r'}} \\')
  for method in [OS,NM,FE,ST]:
   rows.append([pp[method],*coverage_means.loc[(condition,method),coverages]])
 write('habitat_coverage',['Method',*coverages],rows)
 bottles=get('results_31_bottles.csv')
 rows=[]
 for method in ['OmitSource',NM,FE,ST]:
  metrics=[bottles[f'{panel} | {endpoint} | {method}'].mean()
           for panel in ['All sources','Sewage hidden']
           for endpoint in ['unknown_MAE_pp','whole_MAE_pp']]
  rows.append(['FEAST' if method==FE else method,*metrics])
 write('lake_bottles',['Method','Unknown','Whole','Unknown','Whole'],rows,
       ['',r'\multicolumn{2}{c}{All stocks represented}',r'\multicolumn{2}{c}{Sewage withheld}'])
 print('Verified component fractions and benchmark scores. Generated specimen, habitat and paired comparisons.')
if __name__=='__main__':main()
