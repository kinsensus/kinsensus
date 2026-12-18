#!/usr/bin/env python
"""03 - Build the CatPred input file, one pair per two adjacent rows.

Each pair is submitted as its wild-type row followed by its mutant row, and the
whole file is sorted by sequence length, so both sides of a pair meet the same
padding inside a batch. See 05_probe_batch.py for why that matters.

Input : data/pairs_full_annotated.csv or data/pairs_heldout.csv
Output: the CatPred input CSV and a map from pdbpath back to pair and side
"""
import argparse
import os

import pandas as pd


def main(pairs_csv, out_csv, map_csv, tag):
    d = pd.read_csv(pairs_csv).sort_values('wt_len').reset_index(drop=True)
    rows = []
    for i, r in enumerate(d.itertuples()):
        for seq, side in ((r.wt_seq, 'WT'), (r.mut_seq, 'MUT')):
            rows.append({'Substrate': r.substrate, 'SMILES': r.smiles,
                         'sequence': seq,
                         'pdbpath': '%s%05d_%s.pdb' % (tag, i, side.lower()),
                         'pair': i, 'side': side})
    inp = pd.DataFrame(rows)

    same = (d.wt_seq.str.len() == d.mut_seq.str.len()).all()
    print('pairs: %d | rows: %d' % (len(d), len(inp)))
    print('sequence length: %d - %d' % (inp.sequence.str.len().min(),
                                        inp.sequence.str.len().max()))
    print('both sides of every pair equal length: %s' % same)
    if not same:
        raise SystemExit('a pair has sides of different length, check filter 01')

    os.makedirs(os.path.dirname(out_csv) or '.', exist_ok=True)
    inp[['Substrate', 'SMILES', 'sequence', 'pdbpath']].to_csv(out_csv)
    inp[['pair', 'side', 'pdbpath']].to_csv(map_csv, index=False)
    d.to_csv(pairs_csv.replace('.csv', '_sorted.csv'), index=False)
    print('written: %s, %s' % (out_csv, map_csv))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pairs', required=True)
    ap.add_argument('--out', required=True, help='CatPred input CSV')
    ap.add_argument('--map', required=True, help='pdbpath to pair map')
    ap.add_argument('--tag', default='p', help='prefix for pdbpath names')
    a = ap.parse_args()
    main(a.pairs, a.out, a.map, a.tag)
