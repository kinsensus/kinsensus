#!/usr/bin/env python
"""02 - Filter the pairs and annotate training-set membership.

Input : data/dlkcat_pairs.csv (from 01), the CatPred-DB training files and the
        DLKcat train/val splits shipped with CatPred.
Output: data/pairs_full_annotated.csv  - the canonical set
        data/pairs_heldout.csv         - pairs the mutant-trained checkpoint never saw

Filters: 1-3 substitutions, wild-type length 150-1000, the 20 standard amino
acids only, and repeated measurements of one mutation collapsed to the median.
"""
import argparse
import glob
import os

import pandas as pd

STANDARD = set('ACDEFGHIKLMNPQRSTVWY')


def only_standard(seq):
    return isinstance(seq, str) and set(seq) <= STANDARD


def read_sequences(paths):
    seqs = set()
    for f in paths:
        d = pd.read_csv(f, usecols=lambda c: c == 'sequence')
        if 'sequence' in d.columns:
            seqs |= set(d.sequence.dropna())
    return seqs


def main(pairs_csv, catpred_dir, dlkcat_dir, outdir):
    d = pd.read_csv(pairs_csv)
    d['enzyme'] = d.ec + ' | ' + d.organism
    d['wt_len'] = d.wt_seq.str.len()
    d['abs_fold'] = d.log10_fold.abs()
    print('pairs in: %d' % len(d))

    d = d[d.n_mut.between(1, 3) & d.wt_len.between(150, 1000)]
    print('after substitution and length filters: %d' % len(d))

    before = len(d)
    d = (d.sort_values('abs_fold')
          .groupby(['enzyme', 'mutation', 'mut_seq'], as_index=False)
          .agg({'ec': 'first', 'organism': 'first', 'substrate': 'first',
                'smiles': 'first', 'n_mut': 'first', 'wt_kcat': 'median',
                'mut_kcat': 'median', 'log10_fold': 'median',
                'wt_seq': 'first', 'wt_len': 'first'}))
    d['abs_fold'] = d.log10_fold.abs()
    print('after collapsing repeats: %d (was %d)' % (len(d), before))

    ok = d.wt_seq.map(only_standard) & d.mut_seq.map(only_standard)
    if (~ok).any():
        bad = set()
        for s in list(d[~ok].wt_seq) + list(d[~ok].mut_seq):
            bad |= set(s) - STANDARD
        print('dropped for non-standard residues %s: %d' % (sorted(bad), (~ok).sum()))
    d = d[ok].copy()

    # --- CatPred training data: does it hold these sequences ---
    cp = read_sequences(sorted(glob.glob(
        os.path.join(catpred_dir, '*', '*-random_trainvaltest.csv'))))
    print('\nCatPred training sequences: %d' % len(cp))
    d['wt_in_catpred_train'] = d.wt_seq.isin(cp)
    d['mut_in_catpred_train'] = d.mut_seq.isin(cp)
    print('  wild types in training : %d / %d (%.1f%%)'
          % (d.wt_in_catpred_train.sum(), len(d), 100 * d.wt_in_catpred_train.mean()))
    print('  mutants in training    : %d / %d'
          % (d.mut_in_catpred_train.sum(), len(d)))

    # --- what the mutant-trained checkpoint learned from ---
    seen = read_sequences([
        os.path.join(dlkcat_dir, 'Kcat_combination_0918_wildtype_mutant_%s.csv' % s)
        for s in ('train', 'val')])
    d['mut_seen_by_dlkcat_model'] = d.mut_seq.isin(seen)
    d['wt_seen_by_dlkcat_model'] = d.wt_seq.isin(seen)
    held = d[~d.mut_seen_by_dlkcat_model].copy()
    print('\nheld out from the mutant-trained checkpoint: %d pairs, %d enzymes'
          % (len(held), held.enzyme.nunique()))

    for name, g in (('canonical', d), ('held-out', held)):
        print('\n%s effect sizes:' % name)
        for lo, hi, label in ((0, .3, '<2-fold'), (.3, 1, '2-10'),
                              (1, 2, '10-100'), (2, 99, '>100-fold')):
            print('  %-10s %d' % (label, ((g.abs_fold >= lo) & (g.abs_fold < hi)).sum()))

    os.makedirs(outdir, exist_ok=True)
    d.to_csv(os.path.join(outdir, 'pairs_full_annotated.csv'), index=False)
    held.to_csv(os.path.join(outdir, 'pairs_heldout.csv'), index=False)
    print('\nwritten to %s' % outdir)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pairs', default='data/dlkcat_pairs.csv')
    ap.add_argument('--catpred-dir', required=True,
                    help='CatPred-DB/data, holding kcat/, km/, ki/')
    ap.add_argument('--dlkcat-dir', required=True,
                    help='CatPred-DB/external_data, holding the DLKcat splits')
    ap.add_argument('--outdir', default='data')
    a = ap.parse_args()
    main(a.pairs, a.catpred_dir, a.dlkcat_dir, a.outdir)
