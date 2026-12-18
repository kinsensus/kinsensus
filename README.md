# Kinsensus

Does a k_cat predictor notice when one residue of an enzyme changes?

This repository holds the benchmark that answers that, the code that builds it,
and the results for the predictors tested so far.

## What is here

Published k_cat predictors are scored on enzymes they have not seen, split by
sequence identity. That measures generalisation across enzyme families. It does
not measure whether a model responds to a point mutation in an enzyme it knows,
which is the question enzyme engineering asks. The two are independent, and the
second is not reported anywhere.

The benchmark is 4,376 wild-type/mutant pairs over 766 enzymes. Each pair was
measured in the same study, on the same enzyme and substrate, so the two sides
differ only by the mutation. 1,015 pairs have a measured effect above 100-fold
and 1,087 below 2-fold, which gives a clean separation task: can a model tell
them apart?

A model scores well if the absolute change it predicts is larger for the
high-effect group. The score is the area under the ROC curve, where 0.5 is
chance.

## Results so far

| Checkpoint | Training data | ROC area (95% CI) |
| --- | --- | --- |
| CatPred, released | CatPred-DB, no mutants | 0.520 (0.451-0.586) |
| CatPred, no-regularisation ablation | CatPred-DB, no mutants | 0.557 (0.491-0.621) |
| CatPred architecture, DLKcat data | 5,989 mutant records | 0.728 (0.665-0.784) |

Measured on 576 pairs none of the three was trained on. The checkpoints come
from one group and share a code base, so the comparison varies the training
data and holds the architecture fixed.

The cause is visible in the data. Across CatPred's k_cat, K_M and K_i training
files, not one of 22,549 UniProt accessions carries a second sequence. A point
mutant is deposited under its parent's accession, so keeping one sequence per
accession removes every variant. The exclusion is a side effect of
deduplication and is invisible in the benchmark the model is scored on, because
that benchmark is filtered the same way.

## Reproducing it

Scripts run in order. Each prints what it did and takes `--help`.

    scripts/01_build_pairs.py       DLKcat records -> wild-type/mutant pairs
    scripts/02_annotate_pairs.py    filter, collapse repeats, flag training-set membership
    scripts/03_make_inputs.py       pairs -> model input, two adjacent rows per pair
    scripts/04_run_checkpoints.sh   run the CatPred checkpoints
    scripts/05_probe_batch.py       test whether neighbours in the file change a prediction
    scripts/06_score.py             ROC areas, correlations, bootstrap intervals

Pairs are submitted as two adjacent rows of equal length because a prediction
depends on which other sequences share its batch: moving one sequence from
short neighbours to long ones shifted its prediction by up to 0.46 log10 units
for one checkpoint. `05_probe_batch.py` reproduces that. Sorting by length and
keeping each pair together removes it from the comparison. Doing so changed
every ROC area here by at most 0.004.

Repeating a whole run reproduces every row exactly, so the pipeline is
otherwise deterministic.

## Data

| File | Contents |
| --- | --- |
| `data/pairs_full_annotated.csv` | the 4,376 pairs, with measured k_cat for both sides and training-set flags |
| `data/pairs_heldout.csv` | the 576 pairs held out from the mutant-trained checkpoint |
| `results/*_long.csv` | measured against predicted effect, per pair and per checkpoint |
| `results/*_summary.csv` | one row per checkpoint |
| `patches/` | the changes needed to run CataPro on CPU, with the equivalence check |

Measured values come from the DLKcat compilation of BRENDA and SABIO-RK records
and are redistributed under that dataset's terms. Model checkpoints are their
authors' own public releases and are not redistributed here.

## Adding a predictor

Produce a CSV with a `pdbpath` column matching the map from `03_make_inputs.py`
and a prediction column named `Prediction_log10` or `pred_log10[kcat(s^-1)]`,
then pass it to `06_score.py` as `--pred yourmodel=path.csv`.

## Licence

GPL-3.0. See `LICENCE.txt`.
