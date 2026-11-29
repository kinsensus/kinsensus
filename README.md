# Kinsensus

Consensus and reliability reporting for enzyme variant effect prediction.

Kinsensus runs several published predictors on the same enzyme variant,
measures how far they agree, and reports whether that prediction can be
trusted — rather than producing a single point estimate.

**Status:** under development. Not yet released.

## What it does

- Runs a panel of published kinetic and stability predictors on one variant
- Scores agreement *across* methodological families, not within them
- Reports an applicability-domain warning based on sequence identity to
  training data
- Shows every individual predictor result, nothing hidden

## Panel

| Tool | Family | Output |
|---|---|---|
| CatPred | Protein language model | kcat, Km, Ki, uncertainty |
| UniKP | Protein language model | kcat, Km, kcat/Km |
| CataPro | Protein language model | kcat, Km, kcat/Km |
| ENKIE | Bayesian | kcat, Km, uncertainty interval |
| DDMut | Structural signature | ΔΔG |
| DynaMut2 | Structural signature | ΔΔG, ΔTm, flexibility |

Each tool retains its own license. See `tools/*/LICENSE-NOTICE.md`.

## Developed at

Ağrı İbrahim Çeçen University, Ağrı, Türkiye

## License

GPL-3.0