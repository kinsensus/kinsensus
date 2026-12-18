#!/usr/bin/env python
"""01 - Build wild-type/mutant kcat pairs from the DLKcat compilation.

Input : DLKcat/DeeplearningApproach/Data/database/Kcat_combination_0918_wildtype_mutant.json
Output: data/dlkcat_pairs.csv

A pair needs the same EC number, organism, substrate name and SMILES, one
wild-type sequence in that group, and a mutant sequence of the same length.
Mutations are read off as the positions where the two sequences differ.
"""
import argparse
import collections
import csv
import json
import math
import os
import statistics


def mutations(wt, mut):
    return ['%s%d%s' % (a, i + 1, b)
            for i, (a, b) in enumerate(zip(wt, mut)) if a != b]


def main(src, out):
    with open(src) as fh:
        records = json.load(fh)
    print('records read: %d' % len(records))
    print('types: %s' % dict(collections.Counter(r['Type'] for r in records)))

    groups = collections.defaultdict(list)
    for r in records:
        groups[(r['ECNumber'], r['Organism'], r['Substrate'], r['Smiles'])].append(r)

    pairs, dropped = [], collections.Counter()
    for key, members in groups.items():
        wts = [m for m in members if m['Type'] == 'wildtype']
        muts = [m for m in members if m['Type'] != 'wildtype']
        if not wts or not muts:
            continue
        wt_seqs = {m['Sequence'] for m in wts}
        if len(wt_seqs) != 1:
            dropped['several wild-type sequences'] += 1
            continue
        wt_seq = wt_seqs.pop()
        wt_vals = [float(m['Value']) for m in wts if float(m['Value']) > 0]
        if not wt_vals:
            dropped['no positive wild-type value'] += 1
            continue
        wt_val = statistics.median(wt_vals)

        by_seq = collections.defaultdict(list)
        for m in muts:
            by_seq[m['Sequence']].append(float(m['Value']))

        for mut_seq, vals in by_seq.items():
            vals = [v for v in vals if v > 0]
            if not vals:
                dropped['no positive mutant value'] += 1
                continue
            if len(mut_seq) != len(wt_seq):
                dropped['length differs from wild type'] += 1
                continue
            muts_named = mutations(wt_seq, mut_seq)
            if not muts_named:
                dropped['identical to wild type'] += 1
                continue
            if len(muts_named) > 3:
                dropped['more than three substitutions'] += 1
                continue
            mut_val = statistics.median(vals)
            pairs.append(dict(
                ec=key[0], organism=key[1], substrate=key[2], smiles=key[3],
                mutation='/'.join(muts_named), n_mut=len(muts_named),
                wt_kcat=wt_val, mut_kcat=mut_val,
                log10_fold=math.log10(mut_val / wt_val),
                wt_seq=wt_seq, mut_seq=mut_seq))

    print('\npairs built: %d' % len(pairs))
    print('distinct enzymes (EC + organism): %d'
          % len({(p['ec'], p['organism']) for p in pairs}))
    print('\ndropped:')
    for reason, n in dropped.most_common():
        print('  %-32s %d' % (reason, n))

    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(pairs[0].keys()))
        w.writeheader()
        w.writerows(pairs)
    print('\nwritten: %s' % out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--src', required=True, help='DLKcat combination JSON')
    ap.add_argument('--out', default='data/dlkcat_pairs.csv')
    a = ap.parse_args()
    main(a.src, a.out)
