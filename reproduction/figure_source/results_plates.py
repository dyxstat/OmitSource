"""Regenerate the five multi-panel results figures from the archived source data.
Run from figure_source/make_figures.py or directly. Coordinates below are millimetres.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from make_figures import ref, habitat_report, obs, D, OUT, OS, RAW, NM, FE, ST, colors as col
font='/System/Library/Fonts/Supplemental/Arial.ttf'
if Path(font).is_file():font_manager.fontManager.addfont(font)
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8.4,
 'axes.labelsize':8.4,'xtick.labelsize':8.0,'ytick.labelsize':8.0,'legend.fontsize':8.0,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'OmitSource-plates-1',
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,'xtick.major.size':2.0,'ytick.major.size':2.0,
 'xtick.major.width':.5,'ytick.major.width':.5,'axes.labelpad':2,'xtick.major.pad':2,'ytick.major.pad':2,
 'text.color':'black','axes.labelcolor':'black','xtick.labelcolor':'black','ytick.labelcolor':'black','axes.edgecolor':'#66747a','xtick.color':'#3b494f','ytick.color':'#3b494f'})
ms=[OS,RAW,NM,FE,ST]; lab={OS:'OmitSource',RAW:'Initial fit',NM:NM,FE:'FEAST',ST:ST}
sym=dict(zip(ms,['o','o','s','^','D']))
ink='#26363c'; muted='#697980'; soft='#a5b1b4'; pale='#e0e6e5'; oc='#ca9651'; teal=col[OS]
error_scale = LinearSegmentedColormap.from_list('error', ['#91a8b8', '#c8d5de', '#f4f6f8'])
def df(n):return pd.read_csv(D/n)
class Plate:
 def __init__(self, h, gutter=0):
  self.w, self.h, self.gutter = 178, h, gutter
  self.f = plt.figure(figsize=(self.w/25.4, h/25.4), facecolor='white')
 def plot_x(self, x):
  return self.gutter + x * (self.w-self.gutter)/self.w
 def axis(self, x, y, w, h):
  return self.f.add_axes([self.plot_x(x)/self.w, 1-(y+h)/self.h,
                          w*(self.w-self.gutter)/self.w**2, h/self.h])
 def text(self, x, y, s, **kw):
  return self.f.text(self.plot_x(x)/self.w, 1-y/self.h, s, ha=kw.pop('ha','left'),
                     va=kw.pop('va','center'), **kw)
 def title(self, left, center, y, letter, title):
  self.text(left, y, letter.rstrip('.')+'.', fontsize=10, fontweight='bold')
  self.text(center, y, title, ha='center', fontsize=8.7, fontweight='bold')
 def group(self, center_y, label):
  self.f.text(self.gutter/(2*self.w), 1-center_y/self.h, label, ha='center', va='center',
              rotation=90, multialignment='center', fontsize=9, fontweight='bold')
 def legend(self, center, y, handles, ncol=None, **options):
  style = dict(handlelength=1.15, columnspacing=1.2, handletextpad=.4, borderpad=0)
  style.update(options)
  anchor = .5 if center is None else self.plot_x(center)/self.w
  return self.f.legend(handles=handles, loc='center', bbox_to_anchor=(anchor, 1-y/self.h),
                       frameon=False, ncol=ncol or len(handles), **style)
 def method_key(self, center, y, methods):
  return self.legend(center, y, [mh(m) for m in methods], fontsize=8.2,
                     columnspacing=.7, handlelength=.95, handletextpad=.32, labelspacing=.25)
 def save(self,name):
  self.f.savefig(OUT/(name+'.pdf'),metadata={'Creator':'OmitSource figure source','CreationDate':None,'ModDate':None})
  self.f.savefig(OUT/(name+'.svg'),metadata={'Creator':'OmitSource figure source','Date':None})
  plt.close(self.f)
def mh(m):return Line2D([],[],color=col[m],marker=sym[m],lw=1,ms=3.3,mfc='white' if m==RAW else col[m],label=lab[m])
def item(name,color,marker='o',hollow=False):return Line2D([],[],color=color,marker=marker,lw=0,ms=4,mfc='white' if hollow else color,label=name)
def chip(name,color):return Patch(facecolor=color,edgecolor='none',label=name)
def series(a,x,y,m,join=True):
 a.plot(x,y,color=col[m],lw=1.15 if m==OS else .77,marker=sym[m],ms=3.3 if m==OS else 2.8,mew=.65,mfc='white' if m==RAW else col[m],ls='-' if join else 'none',zorder=4 if m==OS else 2)
def diag(a,lo,hi):a.plot([lo,hi],[lo,hi],ls=(0,(3,2)),lw=.7,color=muted,zorder=0)
def clean_rows(a):
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
def cells(a,M,xl,yl,vmax,num=False,fmt='.1f'):
 u=np.asarray(M);assert np.isfinite(u).all() and u.min()>=0 and u.max()<=vmax
 a.pcolormesh(np.arange(u.shape[1]+1),np.arange(u.shape[0]+1),u,cmap=error_scale,vmin=0,vmax=vmax,edgecolors='white',linewidth=.7,rasterized=False)
 a.set(xticks=np.arange(len(xl))+.5,xticklabels=xl,yticks=np.arange(len(yl))+.5,yticklabels=yl,ylim=(len(yl),0));a.tick_params(length=0)
 for sp in a.spines.values():sp.set_visible(False)
 if num:
  for i in range(u.shape[0]):
   for j in range(u.shape[1]):
    a.text(j+.5,i+.5,('<0.1' if fmt=='.1f' and 0<u[i,j]<.05 else format(u[i,j],fmt)),va='center',ha='center',fontsize=8.0,fontweight='bold' if i==0 and yl[0]=='OmitSource' else 'normal')
def mixture_accuracy():
    from sourceid_scores import source_rows

    methods = [OS, NM, FE, ST]
    p = Plate(215, gutter=11)
    p.group(23, 'All nine sets')
    p.title(1, 39, 4, 'a', 'Mean absolute error (pp)')
    targets = ref.query("simulation == 'I' and arm in ['one', 'five']")
    errors = targets.groupby(['method', 'arm'])[['whole_mae', 'unknown_mae']].mean()
    matrix = [[errors.loc[(m,arm),metric] for metric in ['whole_mae','unknown_mae']
               for arm in ['one','five']] for m in methods]
    ax = p.axis(21,14,36,22)
    cells(ax,matrix,['1','5','1','5'],[lab[m] for m in methods],35,True,'.2f')
    p.text(30,10,'Whole mixture',ha='center')
    p.text(48,10,'Unknown',ha='center')
    p.text(39,44,'Number of unknown sources',ha='center')

    scores = df('sim1_set_scores.csv')
    for j,arm in enumerate(['one','five']):
        x = 62 + 58*j
        p.title(x,x+33,4,'bc'[j],['One unknown source','Five unknown sources'][j])
        ax = p.axis(x+12,12,42,25)
        for method in reversed(methods):
            curve = scores[scores.arm.eq(arm) & scores.method.eq(method)].sort_values('setting')
            assert len(curve) == 9
            series(ax,curve.setting,curve.whole_mae,method)
        ax.set(xticks=[.1,.3,.5,.7,.9],yticks=[0,3,6,9],xlim=(.06,.94),ylim=(0,9),
               xlabel='Nominal divergence',ylabel='Whole-mixture MAE (pp)')

    levels = [.8,.7,.6]
    f = source_rows()
    f = f[f.method.isin([lab[m] for m in methods]) & f.setting.isin(levels)]
    largest_unused = 100*f.loc[f.truth.eq(0),'estimate'].max()
    for arm,top,letters,heading in [('one',55,'def','One unknown source'),
                                   ('five',130,'ghi','Five unknown sources')]:
        p.group(top+32, heading)
        for j,level in enumerate(levels):
            x = 1 + 59*j
            p.title(x,x+33.5,top+3,letters[j],f'Nominal divergence {level:.1f}')
            dose_axis = p.axis(x+12,top+10,43,22)
            diag(dose_axis,0,90)
            zero_axis = p.axis(x+21,top+46,34,16)
            panel = f[f.arm.eq(arm) & f.setting.eq(level)]
            for index, method in enumerate(methods):
                rows = panel[panel.method.eq(lab[method])]
                unknown = rows[rows.source.eq('Unknown')].groupby('dose').estimate
                assert len(unknown) == 9 and unknown.size().eq(3).all()
                dose = unknown.mean().mul(100)
                series(dose_axis,dose.index,dose,method)
                unused = rows.loc[rows.truth.eq(0), 'estimate'].mul(100)
                assert len(unused) == 135
                color = col[method]
                zero_axis.boxplot(unused,positions=[index],widths=.53,manage_ticks=False,
                                  orientation='horizontal',patch_artist=True,
                                  boxprops=dict(facecolor=mpl.colors.to_rgba(color,.28),edgecolor=color),
                                  medianprops=dict(color=color,linewidth=1.3),
                                  whiskerprops=dict(color=color),capprops=dict(color=color),
                                  flierprops=dict(marker='.',markeredgewidth=0,markerfacecolor=color,markersize=3))
            dose_axis.set(xlim=(6,94),ylim=(-2,94),xticks=[10,50,90],yticks=[0,30,60,90],
                          xlabel='True unknown proportion (%)')
            zero_axis.set_xscale('symlog',linthresh=2)
            ticks = [v for v in (0,1,3,10,30,60) if v <= largest_unused*1.07]
            zero_axis.set(xlim=(-.13,largest_unused*1.07),ylim=(3.6,-.6),
                          yticks=range(len(methods)),yticklabels=[lab[m] for m in methods],
                          xticks=ticks,xticklabels=[str(v) for v in ticks],xlabel='Per irrelevant source (%)')
            clean_rows(zero_axis)
            if j == 0:
                dose_axis.set_ylabel('Estimated\nunknown (%)')
            for axis, direction in [(dose_axis,'y'), (zero_axis,'x')]:
                axis.grid(axis=direction,linewidth=.4,color=pale)
                axis.set_axisbelow(True)
    p.method_key(None, 210, methods)
    p.save('fig2_hidden_specimens')


def named_source_accuracy():
    from sourceid_scores import source_rows

    methods = [OS, NM, FE, ST]
    p = Plate(182, gutter=11)
    p.group(24, 'All nine sets')
    p.title(1, 87, 4, 'a', 'False attribution with five unknown sources')
    ax = p.axis(22, 12, 123, 28)
    five = ref.query("simulation == 'I' and arm == 'five'")
    for i, method in enumerate(methods):
        values = five[five.method.eq(method)].groupby('setting').unused_pct.mean()
        assert len(values) == 9
        ax.scatter(values, i + np.linspace(-.2,.2,9), s=7, facecolor='white', edgecolor=col[method], linewidth=.55)
        mean_share = values.mean()
        ax.text(1.10, i, f'{mean_share:.2f}', transform=ax.get_yaxis_transform(),
                ha='center', va='center')
        ax.scatter(mean_share, i, marker='D', s=16, color=col[method])
    ax.set(yticks=range(len(methods)), yticklabels=[lab[m] for m in methods], xticks=[0,10,20,30,40],
           xlim=(-1,43), ylim=(len(methods)-.3,-.7), xlabel='Total proportion assigned to irrelevant sources (%)')
    clean_rows(ax)
    ax.text(1.10, 1.02, 'Mean (%)', transform=ax.transAxes, ha='center', va='bottom',
            fontweight='bold')
    p.group(105, 'Three selected sets')
    nested = df('study_nested.csv.gz')
    unused = nested[nested.source.ne('Unknown') & nested.truth.eq(0)]
    groups = unused.groupby(['arm','method','unused','target'])
    assert (groups.size().to_numpy() == groups.size().index.get_level_values('unused')).all()
    total = groups.estimate.sum().mul(100).reset_index()
    for j, arm in enumerate(['one','five']):
        x = 1 + 90*j
        p.title(x, x+46, 57, 'bc'[j], ['False attribution (one unknown source)', 'False attribution (five unknown sources)'][j])
        ax = p.axis(x+12,64,68,25)
        for method in reversed(methods):
            fits = total[total.arm.eq(arm) & total.method.eq(lab[method])].groupby('unused').estimate
            assert fits.size().to_dict() == {1:81,3:81,5:81}
            curve = fits.mean()
            series(ax, curve.index, curve, method)
        ax.set(xticks=[1,3,5], xlim=(.85,5.15), yticks=[0,5,10,15], ylim=(-.4,16),
               xlabel='Number of irrelevant sources', ylabel='Total assigned (%)')
    levels = [0.8, 0.7, 0.6]
    fractions = source_rows()
    small = fractions[
        fractions.method.isin([lab[method] for method in methods])
        & fractions.setting.isin(levels) & fractions.source.ne('Unknown')
        & fractions.truth.gt(0) & fractions.truth.lt(0.1)
    ].copy()
    small['signed_error'] = 100 * (small.estimate - small.truth)
    lower, upper = small.signed_error.agg(['min', 'max'])
    margin = 0.04 * (upper - lower)
    for panel, arm, heading, x in [
        ('d', 'one', 'Low-abundance error (one unknown source)', 1),
        ('e', 'five', 'Low-abundance error (five unknown sources)', 91),
    ]:
        p.title(x, x+47, 114, panel, heading)
        ax = p.axis(x + 13, 121, 68, 31)
        ax.axhline(0, ls='--', color='black', lw=.7, zorder=0)
        for i, method in enumerate(methods):
            estimates = small[small.arm.eq(arm) & small.method.eq(lab[method])]
            values = [estimates.loc[estimates.setting.eq(level), 'signed_error'] for level in levels]
            color = col[method]
            ax.boxplot(values, positions=np.arange(len(levels)) + (i - 1.5) * .18,
                       widths=.14, manage_ticks=False, patch_artist=True,
                       boxprops=dict(facecolor=mpl.colors.to_rgba(color, .28), edgecolor=color, lw=.8),
                       medianprops=dict(color=color, lw=1.15),
                       whiskerprops=dict(color=color, lw=.65), capprops=dict(color=color, lw=.65),
                       flierprops=dict(marker='.', markersize=2.0, markerfacecolor=color,
                                       markeredgewidth=0, alpha=.65))
        ax.set(xticks=range(len(levels)), xticklabels=[f'{level:.1f}' for level in levels],
               xlim=(-.52, 2.52), ylim=(lower - margin, upper + margin),
               yticks=np.arange(5 * np.ceil((lower - margin) / 5), upper + margin, 5),
               xlabel='Nominal inter-source divergence', ylabel='Estimate − truth (pp)')
    p.method_key(None, 168, methods)
    p.legend(None, 176, [item('Specimen set (a)', ink, 'o', True),
                         item('Mean across sets (a)', ink, 'D')])
    p.save('fig3_named_sources')


def habitat_coverage():
    p = Plate(202, gutter=10)
    methods = [OS, NM, FE, ST]
    coverages = list(range(1, 11))
    conditions = [('complete', 'All contributing habitats represented'),
                  ('hidden', 'One contributing habitat withheld')]
    means = habitat_report.groupby(['arm', 'method', 'setting'])[['whole_mae', 'unknown_mae']].mean()

    p.group(43, 'Whole-mixture MAE (pp)')
    p.group(148, 'Unknown-source MAE (pp)')
    norm = mpl.colors.Normalize(vmin=3, vmax=11)
    for i, (arm, title) in enumerate(conditions):
        top = 4 + 40 * i
        p.title(1, 103.5, top, 'ab'[i], title)
        ax = p.axis(33, top + 5, 141, 20)
        scores = means.loc[arm, 'whole_mae'].unstack('setting').loc[methods, coverages]
        ax.pcolormesh(np.arange(11), np.arange(5), scores.to_numpy(),
                      cmap=error_scale, norm=norm, edgecolors='white', linewidth=.45)
        best = scores.min(axis=0)
        for j, method in enumerate(methods):
            for k, v in enumerate(coverages):
                value = scores.at[method, v]
                best_method = np.isclose(value, best[v], rtol=0, atol=1e-10)
                ax.text(k + .5, j + .5, f'{value:.2f}', ha='center', va='center',
                        fontsize=8.4, color='black', weight='bold' if best_method else 'normal')
        ax.set(xticks=np.arange(10) + .5, xticklabels=coverages,
               yticks=np.arange(4) + .5, yticklabels=[lab[m] for m in methods],
               xlim=(0, 10), ylim=(4, 0))
        ax.tick_params(length=0, pad=2)
        for spine in ax.spines.values():
            spine.set_visible(False)
        p.text(103.5, top+33, 'Reference specimens per habitat', ha='center')
    scale = p.f.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=error_scale),
                         cax=p.axis(84.5, 82, 38, 1.8), orientation='horizontal',
                         ticks=[3, 7, 11])
    scale.ax.tick_params(labelsize=7.5, pad=1, length=1.5)
    scale.outline.set_visible(False)

    for j, (arm, title) in enumerate(conditions):
        x = 1 + 90 * j
        p.title(x, x + 47, 98, 'cd'[j], title)
        ax = p.axis(x + 14, 105, 66, 26)
        curves = means.loc[arm, 'unknown_mae'].unstack('setting').loc[methods, coverages]
        for method in methods:
            series(ax, coverages, curves.loc[method], method)
        ax.set(xlim=(.75, 10.25), ylim=(0, 90), xticks=coverages, xticklabels=coverages,
               yticks=range(0, 81, 20), xlabel='Reference specimens per habitat',
               ylabel='MAE (pp)')

    p.method_key(93, 146, methods)

    p.title(1, 105, 158, 'e', 'Error by collection with one habitat withheld')
    ax = p.axis(38, 164, 134, 24)
    rows = habitat_report.loc[habitat_report.arm.eq('hidden')]
    by_collection = rows.groupby(['unit', 'method']).unknown_mae.mean().unstack()
    design = json.loads((D / 'habitat_design.json').read_text())
    labels = [design['test_omissions'][int(unit) - 1] for unit in by_collection.index]
    y = np.arange(len(labels))
    for method, offset in zip(methods, [-.18, -.06, .06, .18]):
        ax.scatter(by_collection[method], y + offset, marker=sym[method], s=18,
                   facecolor=col[method],
                   edgecolor=col[method], linewidth=.8)
    ax.set(yticks=y, yticklabels=labels, ylim=(len(labels)-.45, -.55), xlim=(0, 85),
           xticks=range(0, 81, 10), xlabel='Unknown-source MAE (percentage points)')
    clean_rows(ax)
    p.save('fig4_habitat_coverage')


def lake_mixtures():
 """Plot the four primary methods on the same 31 Lake Lanier bottles."""
 plate = Plate(173, gutter=12)
 bottles = df('results_31_bottles.csv').set_index('bottle').sort_index()
 fractions = df('source_fractions.csv')
 methods = [OS, FE, ST, NM]
 inputs = {OS: 'OmitSource', FE: 'Standard FEAST', ST: 'SourceTracker', NM: 'SourceID-NMF'}
 true_sewage = bottles['True sewage (%)']
 has_sewage = true_sewage > 0
 assert len(bottles) == 31 and has_sewage.sum() == 25

 def label_axis(axis):
  axis.tick_params(colors='black', labelsize=8.2)
  for side in ('bottom', 'left'):
   axis.spines[side].set_color('black')

 def scores(panel, metric, key):
  return bottles[f'{panel} | {metric} | {inputs[key]}']

 plate.text(1, 4, 'a.', fontsize=10, fontweight='bold')
 plate.group(26, 'Sewage fraction\nrecovery')
 for i, method in enumerate(methods):
  ax = plate.axis(15 + 41.0*i, 12, 34, 30)
  ax.plot([0, 14], [0, 14], color='black', linewidth=.8, linestyle='--', zorder=1)
  ax.scatter(true_sewage, scores('Sewage hidden', 'estimated_unknown_pct', method),
             c=col[method], marker=sym[method], s=15, alpha=.73, linewidths=.25,
             edgecolors='black', zorder=2, clip_on=False)
  ax.set(xlim=(-.7, 14.5), ylim=(-2, 57), xticks=[0, 5, 10], yticks=[0, 25, 50])
  ax.set_title(lab[method], fontsize=8.8, pad=4)
  if i == 0:
   ax.set_ylabel('Estimated unknown (%)')
  else:
   ax.tick_params(labelleft=False)
  label_axis(ax)
 plate.text(93.5, 51, 'Measured sewage cell fraction (%)', ha='center', fontsize=8.6)

 plate.legend(93.5, 58, [Line2D([], [], lw=.8, color='black', ls='--', label='Exact recovery')])
 plate.title(1, 53.5, 70, 'b', 'Lake-water background')
 plate.title(91, 139, 70, 'c', 'Error by sewage status')
 left = plate.axis(25, 77, 57, 25)
 right = plate.axis(107, 77, 64, 25)
 lake = fractions[(fractions.panel == 'All sources') & (fractions.source == 'lake')]
 lake_means = lake.groupby('method')[['true_pct','estimate_pct']].mean()
 measured = lake_means.loc['OmitSource','true_pct']
 left.axvline(measured, color='black', linestyle='--', lw=.85, zorder=0)
 handles = [Line2D([], [], ls='--', color='black', lw=.85,
                   label=f'Measured mean ({measured:.2f}%)')]
 handles.extend(Line2D([], [], marker='o', ls='none', mfc=fill, mec='black', ms=4.5, label=name)
                for fill, name in [('white','Absent (n = 6)'), ('black','Present (n = 25)')])
 for i, method in enumerate(methods):
  val = lake_means.loc[inputs[method], 'estimate_pct']
  left.scatter(val, i, color=col[method], marker=sym[method], s=23, zorder=2)
  error = scores('Sewage hidden', 'unknown_MAE_pp', method)
  for mask, offset, fill in [(~has_sewage, -.12, 'white'), (has_sewage, .12, col[method])]:
   right.scatter(error[mask].mean(), i+offset, s=24, marker=sym[method], facecolor=fill,
                 edgecolor=col[method], linewidth=.95)
 for ax, end, ticks, xlab in [(left,100,[0,25,50,75,100],'Mean lake-water estimate (%)'),
                               (right,55,[0,10,20,30,40,50],'Unknown-source MAE (pp)')]:
  ax.set(xlim=(0,end), xticks=ticks, ylim=(3.45,-.45), yticks=range(4), xlabel=xlab)
  ax.set_yticklabels([lab[m] for m in methods])
  ax.tick_params(axis='y', length=0)
  label_axis(ax)

 plate.text(1, 132, 'd.', fontsize=10, fontweight='bold')
 plate.group(151, 'Whole-mixture\nerror difference')
 contrasts = [FE, ST, NM]
 rng = np.random.default_rng(4131)
 draws = rng.integers(0, len(bottles), size=(10000,len(bottles)))
 for ix, (panel, title) in enumerate([('All sources','All stocks represented'),
                                       ('Sewage hidden','Sewage withheld')]):
  ax = plate.axis(37 + 76*ix, 138, 61, 19)
  ax.axvline(0, color='black', ls='--', lw=.75)
  os_error = scores(panel, 'whole_MAE_pp', OS)
  for i, key in enumerate(contrasts):
   other = scores(panel, 'whole_MAE_pp', key)
   delta = (other - os_error).to_numpy()
   lo, hi = np.quantile(delta[draws].mean(axis=1), [.025,.975])
   color = col[key]
   ax.plot([lo,hi], [i,i], color=color, lw=1.25, solid_capstyle='round')
   ax.plot(delta.mean(), i, marker=sym[key], ms=4, mfc=color,
           mec=color, mew=.9)
  ax.set(xlim=(-.7,10.5), xticks=[0, 2, 4, 6, 8, 10], ylim=(len(contrasts)-.4,-.6), yticks=range(len(contrasts)))
  ax.set_yticklabels([lab[k] for k in contrasts] if ix == 0 else [])
  ax.tick_params(axis='y', length=0)
  ax.set_title(title, fontsize=8.6, pad=3)
  label_axis(ax)
 plate.text(105.5, 167, 'Comparator MAE minus OmitSource MAE (pp)', ha='center', fontsize=8.5)
 plate.legend(53.5, 119, handles[:1])
 plate.legend(139, 119, handles[1:])
 plate.save('fig5_lake_mixtures')


def indoor_surfaces():
    p = Plate(150)
    samples = ['Keyboard 2', 'Counter 3', 'Handle 6', 'Counter 2', 'Incubator 1', 'Chair AZ 2']
    rows = np.arange(len(samples))
    fits = df('all_source_estimates.csv').query(
        "dataset == 'indoor' and origin == 'Refit' and method == 'OmitSource'")
    omit = 100 * fits.pivot(index='sample', columns='source', values='fraction').loc[samples]
    evidence = df('indoor_abundance_checks.csv').set_index('target').loc[samples]
    families = df('indoor_surface_families.csv').set_index('label').loc[samples]
    np.testing.assert_array_equal(families.id, evidence.id)

    p.title(1, 58.5, 4, 'a', 'Estimated source proportions')
    assignments = p.axis(24, 11, 69, 38)
    source_colors = {'Skin': '#86b7ac', 'Gut': '#bc9b84', 'Oral': '#bf8ca1',
                     'Soil': '#998754', 'Unknown': '#adadad'}
    left = np.zeros(len(samples))
    for source, color in source_colors.items():
        values = omit[source].to_numpy()
        present = values > 0
        assignments.barh(rows[present], values[present], left=left[present], color=color, height=.56)
        left += values
    np.testing.assert_allclose(left, 100)
    for sample, value in omit.Skin.nlargest(2).items():
        assignments.text(value/2, samples.index(sample), f'{value:.1f}', ha='center', va='center')
    assignments.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], yticks=rows, yticklabels=samples,
                    ylim=(len(samples)-.5, -.5), xlabel='Source proportion (%)')
    clean_rows(assignments)
    p.title(101, 137.5, 4, 'b', 'Skin-associated families')
    abundance = p.axis(105, 11, 65, 38)
    family_colors = {'Staphylococcaceae': '#7198b7', 'Corynebacteriaceae': '#d4a768',
                     'Propionibacteriaceae': '#b6a4c0'}
    totals = np.zeros(len(samples))
    for family, color in family_colors.items():
        values = families[family].to_numpy()
        present = values > 0
        abundance.barh(rows[present], values[present], left=totals[present], color=color, height=.56)
        totals += values
    np.testing.assert_allclose(totals, families.combined)
    np.testing.assert_allclose(totals, evidence.skin_families_pct)
    for row, value in enumerate(totals):
        abundance.annotate(f'{value:.1f}'.removesuffix('.0'), (value, row), xytext=(3, 0),
                           textcoords='offset points', ha='left', va='center', clip_on=False)
    abundance.set(xlim=(0, 50), xticks=range(0, 51, 10), ylim=(len(samples)-.5, -.5),
                  yticks=[], xlabel='Swab reads (%)')
    abundance.spines['left'].set_visible(False)
    p.title(1, 94.5, 82, 'c', 'Unknown fraction on each surface')
    ax = p.axis(24, 90, 141, 36)
    bounds = evidence.lower_bound_pct
    unknown_color = source_colors['Unknown']
    ax.barh(rows, omit.Unknown, height=.56, color=unknown_color)
    ax.vlines(bounds, rows-.32, rows+.32, color='black', linewidth=1.0, clip_on=False)
    for row, (bound, estimate) in enumerate(zip(bounds, omit.Unknown)):
        minimum = f'{bound:.3f}' if round(bound, 1) == 100 else f'{bound:.1f}'
        ax.annotate(minimum, (bound, row), xytext=(-3, 0), textcoords='offset points',
                    ha='right', va='center')
        ax.annotate(f'{estimate:.1f}'.removesuffix('.0'), (estimate, row), xytext=(3, 0),
                    textcoords='offset points', ha='left', va='center', clip_on=False)
    ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], yticks=rows, yticklabels=samples,
           ylim=(len(samples)-.5, -.5), xlabel='Unknown fraction (%)')
    clean_rows(ax)
    tick = Line2D([], [], marker='|', markersize=8, markeredgewidth=1.0, color='black',
                  linestyle='none', label='Minimum required')
    p.legend(58.5, 67, [chip(name, color) for name, color in source_colors.items()],
             handlelength=.85, handletextpad=.30, columnspacing=.62)
    p.legend(137.5, 67, [chip(name, color) for name, color in family_colors.items()], ncol=2,
             handlelength=.85, handletextpad=.30, columnspacing=.9)
    p.legend(94.5, 144, [chip('OmitSource estimate', unknown_color), tick])
    p.save('fig6_indoor_surfaces')


def render():
 mixture_accuracy()
 named_source_accuracy()
 habitat_coverage()
 lake_mixtures()
 indoor_surfaces()


if __name__=='__main__':render()
