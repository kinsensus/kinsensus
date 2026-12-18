#!/usr/bin/env python
"""05 - Probe whether a prediction depends on its neighbours in the input file.

Builds two files holding the same target sequence and substrate: one among the
shortest sequences of the set, one among the longest. A difference between the
two predictions is the padding the target receives from its batch.

Run 04_run_checkpoints.sh on each output, then compare the target's row.
"""
import argparse
import os

import pandas as pd


def main(pairs_csv, outdir, n_neighbours):
    d = pd.read_csv(pairs_csv)
    d['L'] = d.wt_seq.str.len()
    target = d.iloc[0]
    short = d.nsmallest(n_neighbours, 'L')
    long_ = d.nlargest(n_neighbours, 'L')
    print('target length   : %d' % target.L)
    print('short neighbours: %d - %d' % (short.L.min(), short.L.max()))
    print('long neighbours : %d - %d' % (long_.L.min(), long_.L.max()))

    os.makedirs(outdir, exist_ok=True)
    for name, neigh in (('probe_short', short), ('probe_long', long_)):
        rows = [{'Substrate': target.substrate, 'SMILES': target.smiles,
                 'sequence': target.wt_seq, 'pdbpath': 'target.pdb'}]
        for i, r in enumerate(neigh.itertuples()):
            rows.append({'Substrate': r.substrate, 'SMILES': r.smiles,
                         'sequence': r.wt_seq, 'pdbpath': 'n%03d.pdb' % i})
        p = os.path.join(outdir, name + '.csv')
        pd.DataFrame(rows).to_csv(p)
        print('written: %s (%d rows)' % (p, len(rows)))

    print('\nAfter running both through 04, compare the row whose pdbpath is '
          'target.pdb. Any difference is batch composition, not the model.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pairs', default='data/pairs_heldout.csv')
    ap.add_argument('--outdir', default='data/probe')
    ap.add_argument('--n', type=int, default=31, dest='n_neighbours')
    a = ap.parse_args()
    main(a.pairs, a.outdir, a.n_neighbours)
