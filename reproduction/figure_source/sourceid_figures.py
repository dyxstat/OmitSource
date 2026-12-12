"""Supplementary figures for the specimen-matched mixtures, using the main figure style."""
from string import ascii_lowercase

import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from pypdf import PdfWriter

from results_plates import (
    Plate, OUT, OS, NM, FE, ST, col, lab, sym, df, mh, series, diag, muted,
    pale,
)
from sourceid_scores import source_rows

METHODS = (OS, NM, FE, ST)
ARMS = ('one', 'five')
CONDITIONS = ('One unknown source', 'Five unknown sources')
LEVELS = (.8, .7, .6)
FIGURES = [
    ('fig2_hidden_specimens', 'Figure 2. Accuracy of source proportions in specimen-matched mixtures'),
    ('fig3_named_sources', 'Figure 3. Estimation of irrelevant and low-abundance source proportions'),
    ('suppfig1_low_contributors', 'S1. Recovery of low-abundance source proportions'),
    ('suppfig2_simulation_I', 'S2. Agreement between estimated and true source proportions'),
    ('suppfig3_simulation_I', 'S3. Low-abundance sources with one unknown source'),
    ('suppfig4_simulation_I', 'S4. Low-abundance sources with five unknown sources'),
    ('suppfig5_simulation_I', 'S5. Effect of the number of irrelevant sources'),
]


def small_source_density():
    plate = Plate(131)
    counts = source_rows()
    counts = counts[counts.arm.eq('five') & counts.source.ne('Unknown') &
                    counts.truth.gt(0) & counts.truth.lt(.1)]
    means = df('sim1_small_source_bins.csv')
    edges_x, edges_y = np.linspace(0, 10, 21), np.linspace(0, 15, 21)
    shades = ['#e7ecef', '#cad5dc', '#aabbc7', '#839aa9', '#627c8a']
    cmap = mcolors.ListedColormap(shades)
    norm = mcolors.BoundaryNorm([.5, 1.5, 4.5, 14.5, 39.5, np.inf], len(shades))
    for i, method in enumerate(METHODS):
        x, y = 88*(i%2), 56*(i//2)
        plate.title(x+1, x+49.5, y+4, ascii_lowercase[i], lab[method])
        ax = plate.axis(x+15, y+13, 69, 29)
        overflow_ax = plate.axis(x+15, y+9, 69, 2.4)
        rows = counts[counts.method.eq(lab[method])]
        true, estimated = 100*rows.truth.to_numpy(), 100*rows.estimate.to_numpy()
        low = estimated <= 15
        hist, _, _ = np.histogram2d(true[low], estimated[low], bins=(edges_x, edges_y))
        overflow = np.histogram(true[~low], bins=edges_x)[0]
        assert hist.sum() + overflow.sum() == 2080
        ax.pcolormesh(edges_x, edges_y, np.ma.masked_equal(hist.T, 0), cmap=cmap, norm=norm)
        overflow_ax.pcolormesh(edges_x, [0, 1], np.ma.masked_equal(overflow[None, :], 0),
                               cmap=cmap, norm=norm)
        overflow_ax.set_axis_off()
        plate.text(x+14, y+10.2, '>15', ha='right', fontsize=8)
        ax.plot([0, 10], [0, 10], color='white', lw=1.8, zorder=2)
        ax.plot([0, 10], [0, 10], color=muted, ls=(0, (3, 2)), lw=.8, zorder=3)
        bins = means[means.arm.eq('five') & means.method.eq(method)].sort_values('bin')
        assert bins.n.sum() == 2080
        ax.plot(bins.mean_true, bins.mean_est, color='white', lw=2.4, zorder=4)
        ax.plot(bins.mean_true, bins.mean_est, color=col[method], lw=1.15, marker=sym[method],
                markersize=3.8, markeredgecolor='white', markeredgewidth=.55, zorder=5)
        ax.set(xticks=[0, 2, 4, 6, 8, 10], yticks=[0, 5, 10, 15],
               xlim=(0, 10), ylim=(0, 15))
        if i % 2 == 0:
            ax.set_ylabel('Estimated proportion (%)')
        ax.set_xlabel('True proportion (%)')
    plate.legend(None, 116, [Patch(facecolor=c, label=label) for c, label in
                 zip(shades, ('1', '2–4', '5–14', '15–39', '40+'))],
                 title='Estimates per cell', title_fontsize=7.8,
                 fontsize=7.8, handlelength=.85, columnspacing=.65)
    plate.legend(None, 126, [
        Line2D([], [], color='black', lw=1.15, label='Bin mean'),
        Line2D([], [], color=muted, ls=(0,(3,2)), lw=.8, label='Exact recovery')],
        fontsize=7.8, handlelength=1.1)
    plate.save('suppfig1_low_contributors')


def mixture_agreement():
    plate = Plate(159)
    keys = ['arm', 'method', 'setting']
    scores = df('sim1_set_scores.csv')
    scores = scores[scores.method.isin(METHODS)].copy()
    scores['method'] = scores.method.map(lab)
    targets = df('study_targets.csv.gz')
    targets = targets[targets.method.isin([lab[m] for m in METHODS])]
    correlations = targets.groupby(keys, as_index=False).agg(pcc=('pcc', 'mean'), n=('target', 'size'))
    data = scores.merge(correlations, on=keys, validate='one_to_one')
    assert len(data) == 72 and data.n.eq(27).all()
    for i, (metric, label) in enumerate([('whole_mae', 'Whole-mixture MAE (pp)'),
                                         ('js_distance', 'JS distance'), ('pcc', 'Pearson r')]):
        low, high = data[metric].agg(['min', 'max'])
        ylim = (0, 9) if i == 0 else (0, high*1.06) if i == 1 else (max(-1, low-.055), 1.035)
        for j, arm in enumerate(ARMS):
            x, y = 88*j, 4+49*i
            ax = plate.axis(x+15, y+6, 68, 27)
            plate.title(x+1, x+49, y, ascii_lowercase[2*i+j], CONDITIONS[j])
            for method in reversed(METHODS):
                rows = data[data.arm.eq(arm) & data.method.eq(lab[method])].sort_values('setting')
                series(ax, rows.setting, rows[metric], method)
            ax.set(xlim=(.06, .94), xticks=[.1, .3, .5, .7, .9], ylim=ylim)
            if i == 0:
                ax.set_yticks([0, 3, 6, 9])
            if j == 0:
                ax.set_ylabel(label)
            ax.set_xlabel('Nominal inter-source divergence')
    plate.method_key(None, 154, METHODS)
    plate.save('suppfig2_simulation_I')


def individual_estimates(frame, arm, number):
    plate = Plate(155, gutter=10)
    eligible = frame[frame.source.ne('Unknown') & frame.truth.gt(0) & frame.truth.lt(.1)
                     & frame.setting.isin(LEVELS)]
    max_estimate = 100*eligible.estimate.max()  # one scale across both figures and all methods
    for i, level in enumerate(LEVELS):
        y = 4+47*i
        plate.group(y+18, f'Divergence {level:.1f}')
        for j, method in enumerate(METHODS):
            x = 43*j
            ax = plate.axis(x+13, y+6, 29.5, 27)
            plate.title(x+1, x+27.75, y, ascii_lowercase[4*i+j], lab[method])
            rows = eligible[eligible.arm.eq(arm) & eligible.setting.eq(level) & eligible.method.eq(lab[method])]
            assert len(rows) == (235, 232, 231)[i]
            true, estimated = 100*rows.truth.to_numpy(), 100*rows.estimate.to_numpy()
            ax.scatter(true, estimated, s=4.5, marker=sym[method], color=col[method],
                       alpha=.50, linewidths=0)
            diag(ax, 0, 10)
            limits = np.array([0, 10])
            ax.plot(limits, np.polyval(np.polyfit(true, estimated, 1), limits), color=col[method], lw=1.15)
            ax.set(xticks=[0, 5, 10], xlim=(-.35, 10.35), ylim=(-1, max_estimate*1.03),
                   yticks=[0, 10, 20, 30])
            if j == 0:
                ax.set_ylabel('Estimated\nproportion (%)')
            ax.set_xlabel('True proportion (%)')
    plate.legend(None, 150, [
        Line2D([], [], color=muted, ls=(0,(3,2)), lw=.8, label='Exact recovery'),
        Line2D([], [], color='black', lw=1.15, label='Linear fit')],
        fontsize=7.5, handlelength=1.05, handletextpad=.25, columnspacing=.65)
    plate.save(f'suppfig{number}_simulation_I')


def irrelevant_sources():
    plate = Plate(190, gutter=10)
    data = df('study_nested_scores.csv.gz')
    estimates = df('study_nested.csv.gz')
    irrelevant = estimates[estimates.source.ne('Unknown') & estimates.truth.eq(0)]
    keys = ['arm', 'setting', 'unused', 'method']
    means = data.groupby(keys).js_distance.mean()
    assert data.groupby(keys).size().eq(27).all()
    largest = 100*irrelevant.estimate.max()
    ticks = [v for v in (0, 1, 3, 10, 30, 60, 100) if v <= largest*1.07]
    for i, arm in enumerate(ARMS):
        y = 92*i
        lower_y = y + 44
        plate.group((y+lower_y+30)/2, CONDITIONS[i])
        for j, level in enumerate(LEVELS):
            x = 59*j
            plate.title(x+1, x+35, y+5, ascii_lowercase[6*i+j], f'Nominal divergence {level:.1f}')
            ax = plate.axis(x+15, y+11, 40, 17)
            bx = plate.axis(x+15, lower_y+7, 40, 20)
            plate.title(x+1, x+35, lower_y, ascii_lowercase[6*i+3+j], f'Nominal divergence {level:.1f}')
            for k, method in enumerate(METHODS):
                groups = [1, 3, 5]
                curve = [means.loc[(arm, level, n, lab[method])] for n in groups]
                series(ax, groups, curve, method)
                rows = irrelevant[irrelevant.arm.eq(arm) & irrelevant.setting.eq(level)
                                  & irrelevant.method.eq(lab[method])]
                values = [100*rows.loc[rows.unused.eq(n), 'estimate'] for n in groups]
                assert [len(v) for v in values] == [27, 81, 135]
                color = col[method]
                bx.boxplot(values, positions=np.array(groups)+(k-1.5)*.31, widths=.25,
                           manage_ticks=False, patch_artist=True,
                           boxprops=dict(facecolor=mcolors.to_rgba(color,.28), edgecolor=color, lw=.8),
                           medianprops=dict(color=color, lw=1.15),
                           whiskerprops=dict(color=color, lw=.65), capprops=dict(color=color, lw=.65),
                           flierprops=dict(marker='.', markersize=2, markerfacecolor=color,
                                          markeredgewidth=0, alpha=.65))
            ax.set(xticks=[1,3,5], xlim=(.24,5.76), ylim=(0,means.max()*1.07))
            bx.set_yscale('symlog', linthresh=2)
            bx.set(xticks=[1,3,5], xlim=(.24,5.76), ylim=(-.13,largest*1.07),
                   yticks=ticks, yticklabels=[str(v) for v in ticks])
            if j == 0:
                ax.set_ylabel('JS distance')
                bx.set_ylabel('Per irrelevant\nsource (%)')
            bx.grid(axis='y', color=pale, lw=.4)
            bx.set_axisbelow(True)
            ax.set_xlabel('Number of irrelevant sources')
            bx.set_xlabel('Number of irrelevant sources')
    plate.method_key(None, 185, METHODS)
    plate.save('suppfig5_simulation_I')


def draw():
    small_source_density()
    mixture_agreement()
    frame = source_rows()
    frame = frame[frame.method.isin([lab[m] for m in METHODS])]
    individual_estimates(frame, 'one', 3)
    individual_estimates(frame, 'five', 4)
    irrelevant_sources()
    writer = PdfWriter()
    for filename, title in FIGURES:
        writer.append(OUT/(filename+'.pdf'), outline_item=title, import_outline=False)
    writer.write(OUT.parent/'simulation_I_figures.pdf')


if __name__ == '__main__':
    draw()
