#!/usr/bin/env python
"""07 - Draw the figures.

Figure 1  a released predictor against the whole pair set
Figure 2  checkpoints of one architecture, trained on different data
Figure 3  what the training data holds

Input : results/<prefix>_long.csv and results/<prefix>_summary.csv from 06
Output: figures/*.png at 400 dpi
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy.stats import mannwhitneyu, spearmanr

TEAL, GREY, LGREY = '#0B6E6E', '#6E6E6E', '#BFBFBF'
HIGH, NEUTRAL = 2.0, 0.3
BIN_EDGES = [-7.7, -4, -3, -2, -1, -0.3, 0.3, 1.5]
BIN_MIDS = [-5.3, -3.5, -2.5, -1.5, -0.65, 0.0, 0.7]


def pick_font():
    have = {f.name for f in font_manager.fontManager.ttflist}
    for name in ('Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'):
        if name in have:
            if name == 'Arial':
                return name
            if name in ('Liberation Sans', 'Helvetica'):
                print('Arial not installed, using %s, which shares its metrics' % name)
            else:
                print('Neither Arial nor a metric-compatible substitute is installed. '
                      'Falling back to %s; the layout will differ from the published '
                      'figures. Install fonts-liberation to match them.' % name)
            return name
    return 'sans-serif'


def style(sizes=(9, 8, 7)):
    base, mid, small = sizes
    plt.rcParams.update({
        'font.family': pick_font(), 'font.size': base,
        'axes.labelsize': base, 'axes.titlesize': base, 'axes.titleweight': 'normal',
        'axes.titlelocation': 'left', 'legend.fontsize': mid,
        'xtick.labelsize': small, 'ytick.labelsize': small,
        'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'legend.frameon': False, 'savefig.dpi': 400,
        'savefig.bbox': 'tight', 'pdf.fonttype': 42, 'ps.fonttype': 42,
    })


def panel_letter(ax, letter, dx=-0.22, dy=1.03):
    ax.text(dx, dy, letter, transform=ax.transAxes,
            fontweight='bold', fontsize=plt.rcParams['font.size'] + 1,
            ha='left', va='bottom')


def auc_of(high, neutral):
    u, _ = mannwhitneyu(high, neutral, alternative='greater')
    return u / (len(high) * len(neutral))


def dose_ylim(curves, floor=(-0.066, 0.034)):
    """Fixed y limits for the dose-response panels.

    The point of these panels is that the predicted range is tiny next to the
    measured one, so the axis must not shrink to the predictions. The floor
    holds the published scale and widens only if a model ever exceeds it.
    """
    lo = min([floor[0]] + [float(np.nanmin(c.values)) * 1.25 for c in curves])
    hi = max([floor[1]] + [float(np.nanmax(c.values)) * 1.25 for c in curves])
    return lo, hi


def dose_curve(d):
    g = d.copy()
    g['bin'] = pd.cut(g.measured, BIN_EDGES, labels=BIN_MIDS)
    return g.groupby('bin', observed=True).predicted.median()


def figure1(long_df, model, outdir):
    d = long_df[long_df.checkpoint == model]
    high, neutral = d[d.abs_fold >= HIGH], d[d.abs_fold < NEUTRAL]
    a = auc_of(high.predicted_abs.values, neutral.predicted_abs.values)
    rho, _ = spearmanr(d.measured, d.predicted)

    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(7.2, 2.75),
        gridspec_kw=dict(width_ratios=[1.30, 1.05, 0.80], wspace=0.48))

    lim = (float(d.measured.min()) - 0.5, float(d.measured.max()) + 0.4)
    axA.plot(lim, lim, ls=(0, (5, 3)), lw=0.9, color='#9A9A9A', zorder=1)
    axA.axhline(0, lw=0.7, color='#D5D5D5', zorder=1)
    axA.scatter(d.measured, d.predicted, s=3.5, color=TEAL, alpha=0.30,
                linewidths=0, zorder=3)
    axA.set_xlim(lim); axA.set_ylim(lim); axA.set_aspect('equal')
    axA.set_xlabel('Measured change (log$_{10}$)')
    axA.set_ylabel('Predicted change (log$_{10}$)')
    axA.set_title('%s measured pairs' % format(len(d), ','))
    axA.text(lim[1] - 0.2, lim[0] + 1.0, r'$\rho$ = %+.3f' % rho,
             fontsize=7, color='#4A4A4A', ha='right', va='center')
    mid = lim[0] + 0.45 * (lim[1] - lim[0])
    axA.text(mid, mid + 0.25, 'perfect prediction', rotation=45,
             rotation_mode='anchor', fontsize=7, color='#7A7A7A',
             ha='left', va='bottom')

    curve = dose_curve(d)
    axB.axhline(0, lw=0.7, color='#C8C8C8', zorder=1)
    axB.plot([float(v) for v in curve.index], curve.values.astype(float),
             '-o', ms=4.3, lw=1.5, color=TEAL, mec='white', mew=0.5, zorder=3)
    axB.set_xlabel('Measured change (log$_{10}$)')
    axB.set_ylabel('Median predicted (log$_{10}$)')
    axB.set_title('No dose response')
    axB.set_ylim(*dose_ylim([curve]))
    axB.text(0.02, 0.03, 'AUC %.3f' % a, transform=axB.transAxes,
             fontsize=7, color='#4A4A4A', va='bottom')
    axB.text(0.02, 0.97, 'note the $y$ scale', transform=axB.transAxes,
             fontsize=7, color='#6B6B6B', va='top')

    counts = sorted(d.n_mut.unique())
    meds = [d[d.n_mut == k].predicted_abs.median() for k in counts]
    ns = [int((d.n_mut == k).sum()) for k in counts]
    xs = np.arange(len(counts))
    axC.bar(xs, meds, width=0.60, zorder=2,
            color=[GREY] * (len(counts) - 1) + [TEAL])
    for x, n, m in zip(xs, ns, meds):
        axC.text(x, m * 1.06, format(n, ','), fontsize=7, color='#6B6B6B',
                 ha='center', va='bottom')
    axC.set_xticks(xs); axC.set_xticklabels([str(k) for k in counts])
    axC.set_xlabel('Substitutions')
    axC.set_ylabel('Median |predicted| (log$_{10}$)')
    axC.set_title('Size, not direction')
    axC.set_ylim(0, max(meds) * 1.30)

    for ax, letter, dx in ((axA, 'a', -0.24), (axB, 'b', -0.30), (axC, 'c', -0.44)):
        panel_letter(ax, letter, dx)
    p = os.path.join(outdir, 'figure1_full_set.png')
    fig.savefig(p); plt.close(fig)
    print('written: %s' % p)


def figure2(long_df, summary, order, labels, outdir):
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(7.2, 3.2),
        gridspec_kw=dict(width_ratios=[1, 1.22], wspace=0.40))
    colours = {order[0]: TEAL}
    for i, m in enumerate(order[1:]):
        colours[m] = ['#4A4A4A', '#7D7D7D', '#9A9A9A'][i % 3]
    markers = ['o', 's', '^', 'D']
    dashes = ['-', '--', (0, (4, 1.5, 1, 1.5)), (0, (1.5, 1.5))]

    ys = np.arange(len(order))[::-1]
    for y, m, mk in zip(ys, order, markers):
        r = summary[summary.checkpoint == m].iloc[0]
        axA.plot([r.auc_lo, r.auc_hi], [y, y], lw=1.7, color=colours[m],
                 solid_capstyle='butt')
        axA.plot(r.auc, y, marker=mk, ms=5.8, color=colours[m],
                 mec='white', mew=0.6, zorder=3)
    axA.axvline(0.5, lw=0.8, ls=(0, (4, 3)), color='#B0B0B0', zorder=0)
    axA.set_yticks(ys); axA.set_yticklabels([labels[m] for m in order])
    axA.set_ylim(-0.75, len(order) - 0.3)
    axA.set_xlabel('Area under ROC curve')
    axA.set_title('Only the mutant-trained\nmodel beats chance')
    axA.text(0.492, -0.42, 'chance', fontsize=7,
             color='#8A8A8A', ha='right', va='center')

    for m, mk, ls in zip(order, markers, dashes):
        curve = dose_curve(long_df[long_df.checkpoint == m])
        axB.plot([float(v) for v in curve.index], curve.values.astype(float),
                 ls=ls, marker=mk, ms=4.3, lw=1.5, color=colours[m],
                 mec='white', mew=0.5, label=labels[m],
                 zorder=3 if m == order[0] else 2)
    axB.axhline(0, lw=0.7, color='#C8C8C8', zorder=1)
    axB.set_ylim(*dose_ylim([dose_curve(long_df[long_df.checkpoint == m])
                             for m in order]))
    axB.text(0.02, 0.97, 'note the $y$ scale', transform=axB.transAxes,
             fontsize=7, color='#6B6B6B', va='top')
    axB.set_xlabel('Measured change in $k_{cat}$\n(log$_{10}$ mutant / wild type)')
    axB.set_ylabel('Median predicted change (log$_{10}$)')
    axB.set_title('Predicted response across the measured range')
    leg = axB.legend(loc='lower right', handlelength=2.2, handletextpad=0.5,
                     borderpad=0.2, labelspacing=0.32)
    for t, m in zip(leg.get_texts(), order):
        t.set_color(colours[m])

    panel_letter(axA, 'a', -0.52)
    panel_letter(axB, 'b', -0.19)
    p = os.path.join(outdir, 'figure2_training_data.png')
    fig.savefig(p); plt.close(fig)
    print('written: %s' % p)


def figure3(counts_csv, summary, order, outdir):
    c = pd.read_csv(counts_csv)
    cp = c[c.veri == 'CatPred-DB'] if 'veri' in c.columns else c
    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(7.2, 2.8),
        gridspec_kw=dict(width_ratios=[1.05, 0.85, 1.0], wspace=0.52))

    params = list(cp.parametre)
    xs = np.arange(len(params)); w = 0.36
    axA.bar(xs - w / 2, cp.satir / 1000, w, color=LGREY,
            label='Measurement records', zorder=2)
    axA.bar(xs + w / 2, cp.protein / 1000, w, color=GREY,
            label='Distinct sequences', zorder=2)
    axA.set_xticks(xs)
    axA.set_xticklabels(['$k_{cat}$', '$K_M$', '$K_i$'][:len(params)])
    axA.set_ylabel('Thousands')
    axA.set_title('One sequence per accession')
    axA.legend(loc='upper right', handlelength=1.3, handletextpad=0.5,
               borderpad=0.2, labelspacing=0.3, fontsize=7)
    axA.text(0.97, 0.58, '0 of %s accessions\nhave a second sequence'
             % format(int(cp.protein.sum()), ','),
             transform=axA.transAxes, fontsize=7, color='#4A4A4A',
             ha='right', va='top')

    kcat = cp[cp.parametre == 'kcat'].iloc[0]
    dlk = c[c.veri == 'DLKcat'].iloc[0]
    wt = [kcat.satir - kcat.mutant_kaydi, dlk.satir - dlk.mutant_kaydi]
    mut = [kcat.mutant_kaydi, dlk.mutant_kaydi]
    xb = np.arange(2)
    axB.bar(xb, np.array(wt) / 1000, 0.55, color=LGREY, label='Wild type', zorder=2)
    axB.bar(xb, np.array(mut) / 1000, 0.55, bottom=np.array(wt) / 1000,
            color=TEAL, label='Mutant', zorder=2)
    axB.set_xticks(xb); axB.set_xticklabels(['CatPred-DB', 'DLKcat'])
    axB.set_ylabel('Thousands of $k_{cat}$ records')
    axB.set_title('Mutants in training')
    axB.legend(loc='upper right', handlelength=1.3, handletextpad=0.5,
               borderpad=0.2, labelspacing=0.3, fontsize=7)
    for x, w_, m_ in zip(xb, wt, mut):
        axB.text(x, (w_ + m_) / 1000 + 0.6, format(int(m_), ','),
                 fontsize=8, ha='center', va='bottom',
                 color=TEAL if m_ else '#4A4A4A')

    n_mut = {order[0]: int(dlk.mutant_kaydi)}
    for m in order[1:]:
        n_mut[m] = 0
    for m, mk in zip(order, ['o', 's', '^', 'D']):
        r = summary[summary.checkpoint == m].iloc[0]
        x = 1 if n_mut[m] else 0
        jit = 0.0 if n_mut[m] else (-0.055 + 0.11 * order[1:].index(m))
        col = TEAL if n_mut[m] else GREY
        axC.plot([x + jit] * 2, [r.auc_lo, r.auc_hi], lw=1.6, color=col,
                 solid_capstyle='butt')
        axC.plot(x + jit, r.auc, mk, ms=5.5, color=col, mec='white',
                 mew=0.6, zorder=3)
    axC.axhline(0.5, lw=0.8, ls=(0, (4, 3)), color='#B0B0B0', zorder=0)
    axC.set_xticks([0, 1])
    axC.set_xticklabels(['none', format(int(dlk.mutant_kaydi), ',')])
    axC.set_xlim(-0.5, 1.5)
    axC.set_xlabel('Mutant records in training')
    axC.set_ylabel('Area under ROC curve')
    axC.set_title('Data sets the sensitivity')
    axC.text(1.45, 0.508, 'chance', fontsize=7, color='#8A8A8A',
             ha='right', va='bottom')

    for ax, letter, dx in ((axA, 'a', -0.26), (axB, 'b', -0.34), (axC, 'c', -0.30)):
        panel_letter(ax, letter, dx)
    p = os.path.join(outdir, 'figure3_training_composition.png')
    fig.savefig(p); plt.close(fig)
    print('written: %s' % p)


def main(a):
    style()
    os.makedirs(a.outdir, exist_ok=True)
    full = pd.read_csv(a.full_long)
    held = pd.read_csv(a.heldout_long)
    summary = pd.read_csv(a.heldout_summary)

    labels = dict(zip(a.order, a.labels)) if a.labels else {m: m for m in a.order}
    figure1(full, a.figure1_model, a.outdir)
    figure2(held, summary, a.order, labels, a.outdir)
    if a.counts:
        figure3(a.counts, summary, a.order, a.outdir)
    else:
        print('no --counts given, skipping figure 3')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full-long', required=True)
    ap.add_argument('--heldout-long', required=True)
    ap.add_argument('--heldout-summary', required=True)
    ap.add_argument('--counts', help='training-set composition counts CSV')
    ap.add_argument('--figure1-model', default='production')
    ap.add_argument('--order', nargs='+',
                    default=['dlkcat', 'production', 'ablation_esm'],
                    help='mutant-trained checkpoint first')
    ap.add_argument('--labels', nargs='+',
                    default=['Mutant-trained', 'Released', 'No reg. term'])
    ap.add_argument('--outdir', default='figures')
    main(ap.parse_args())
