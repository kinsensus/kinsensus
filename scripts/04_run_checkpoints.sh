#!/bin/bash
# 04 - Run the CatPred checkpoints on one input file.
#
# Usage: ./04_run_checkpoints.sh <input.csv> [checkpoint ...]
# Default checkpoints: production ablation_esm ablation_noESM dlkcat
#
# CATPRED_HOME must point at the CatPred working copy, the one holding
# CatPred/demo_run.py and data/pretrained.
set -euo pipefail

INPUT="${1:?usage: 04_run_checkpoints.sh <input.csv> [checkpoint ...]}"
shift || true
CKPTS=("${@:-production ablation_esm ablation_noESM dlkcat}")
: "${CATPRED_HOME:?set CATPRED_HOME to the CatPred working copy}"

cd "$CATPRED_HOME/CatPred"
BASE=$(basename "$INPUT" .csv)

for CK in ${CKPTS[@]}; do
  case $CK in
    production)     P=../data/pretrained/production/kcat ;;
    ablation_esm)   P=../data/pretrained/reproduce_checkpoints/kcat_ablation/seqemb36_attn6_esm_ens10 ;;
    ablation_noESM) P=../data/pretrained/reproduce_checkpoints/kcat_ablation/seqemb36_attn6_ens10 ;;
    dlkcat)         P=../data/pretrained/reproduce_checkpoints/kcat_dlkcat/seed0 ;;
    *) echo "unknown checkpoint: $CK" >&2; exit 1 ;;
  esac
  echo "### $CK started $(date +%H:%M:%S)"
  cp "$INPUT" "demo/${BASE}_${CK}.csv"
  python demo_run.py --parameter kcat \
    --input_file "demo/${BASE}_${CK}.csv" --checkpoint_dir "$P"
  echo "### $CK done $(date +%H:%M:%S)"
done
echo "### all done $(date +%H:%M:%S)"
