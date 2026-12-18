#!/usr/bin/env python
"""06 - Score each checkpoint's mutation sensitivity.

For every pair, predicted effect is the mutant minus the wild-type prediction
of log10 kcat. The score is the area under the ROC curve for separating
mutations measured above 100-fold from those measured below 2-fold, using the
absolute predicted effect, with bootstrap intervals.

Input : the sorted pair file, the pdbpath map from 03, and one prediction CSV
        per checkpoint.
Output: results/<name>_long.csv   one row per pair per checkpoint
        results/<name>_summary.csv one row per checkpoint
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

HIGH, NEUTRAL = 2.0, 0.3          # log10 units: >100-fold and <2-fold
PRED_COLUMNS = ('Prediction_log10', 'pred_log10[kcat(s^-1)]')


def pred_column(df):
    for c in PRED_COLUMNS:
        if c in df.columns:
            return c
    raise SystemExit('no prediction column found, looked for %s' % (PRED_COLUMNS,))


def auc_of(high, neutral):
    u, _ = mannwhitneyu(high, neutral, alternative='greater')
    return u / (len(high) * len(neutral))


def bootstrap_auc(high, neutral, n, rng):
    return np.percentile(
        [auc_of(rng.choice(high, len(high), True), rng.choice(neutral, len(neutral), True))
         for _ in range(n)], [2.5, 97.5])


def score(d, name, rng, n_boot):
    high = d[d.abs_fold >= HIGH]
    neutral = d[d.abs_fold < NEUTRAL]
    a = auc_of(high.predicted_abs.values, neutral.predicted_abs.values)
    lo, hi = bootstrap_auc(high.predicted_abs.values, neutral.predicted_abs.values,
                           n_boot, rng)
    rs, p_s = spearmanr(d.measured, d.predicted)
    ra, p_a = spearmanr(d.abs_fold, d.predicted_abs)
    sign = (np.sign(d.measured) == np.sign(d.predicted)).mean()
    return dict(checkpoint=name, n=len(d), n_high=len(high), n_neutral=len(neutral),
                auc=a, auc_lo=lo, auc_hi=hi,
                rho_signed=rs, p_signed=p_s, rho_abs=ra, p_abs=p_a,
                sign_agreement=sign,
                median_predicted_high=high.predicted_abs.median(),
                median_predicted_neutral=neutral.predicted_abs.median(),
                median_measured_high=high.abs_fold.median())


def main(pairs_csv, map_csv, predictions, outdir, prefix, n_boot, seed):
    pairs = pd.read_csv(pairs_csv).reset_index().rename(columns={'index': 'pair'})
    pmap = pd.read_csv(map_csv)
    rng = np.random.default_rng(seed)

    long_rows, summary = [], []
    for spec in predictions:
        name, path = spec.split('=', 1)
        res = pd.read_csv(path)
        col = pred_column(res)
        j = pmap.merge(res[['pdbpath', col]], on='pdbpath')
        wide = j.pivot(index='pair', columns='side', values=col)
        d = pairs.merge(wide.reset_index(), on='pair')
        d['predicted'] = d.MUT - d.WT
        d['predicted_abs'] = d.predicted.abs()
        d['measured'] = d.log10_fold
        d['checkpoint'] = name
        missing = len(pairs) - len(d)
        if missing:
            print('%s: %d pairs without a prediction' % (name, missing))
        long_rows.append(d[['enzyme', 'mutation', 'n_mut', 'measured', 'abs_fold',
                            'predicted', 'predicted_abs', 'checkpoint']])
        summary.append(score(d, name, rng, n_boot))

        if 'wt_in_catpred_train' in d.columns:
            for label, sub in (('wild type in CatPred training', d[d.wt_in_catpred_train]),
                               ('wild type not in training', d[~d.wt_in_catpred_train])):
                if len(sub) > 40:
                    s = score(sub, '%s [%s]' % (name, label), rng, 200)
                    print('  %-52s n=%5d AUC=%.3f' % (label, s['n'], s['auc']))
        for k in sorted(d.n_mut.unique()):
            sub = d[d.n_mut == k]
            if len(sub) > 40:
                s = score(sub, '%s [%d substitutions]' % (name, k), rng, 200)
                print('  %-52s n=%5d AUC=%.3f median |pred|=%.4f'
                      % ('%d substitutions' % k, s['n'], s['auc'],
                         s['median_predicted_high']))

    out_long = pd.concat(long_rows, ignore_index=True)
    out_sum = pd.DataFrame(summary)
    os.makedirs(outdir, exist_ok=True)
    out_long.to_csv(os.path.join(outdir, prefix + '_long.csv'), index=False)
    out_sum.to_csv(os.path.join(outdir, prefix + '_summary.csv'), index=False)

    pd.set_option('display.width', 200)
    print('\n' + out_sum[['checkpoint', 'n', 'auc', 'auc_lo', 'auc_hi',
                          'rho_signed', 'sign_agreement']].round(4).to_string(index=False))
    print('\nwritten to %s' % outdir)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pairs', required=True, help='the _sorted.csv from 03')
    ap.add_argument('--map', required=True)
    ap.add_argument('--pred', required=True, nargs='+', metavar='NAME=PATH',
                    help='one per checkpoint, e.g. production=results/x.csv')
    ap.add_argument('--outdir', default='results')
    ap.add_argument('--prefix', default='scores')
    ap.add_argument('--bootstrap', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=20261218)
    a = ap.parse_args()
    main(a.pairs, a.map, a.pred, a.outdir, a.prefix, a.bootstrap, a.seed)
