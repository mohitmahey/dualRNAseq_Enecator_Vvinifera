#!/usr/bin/env bash
# ============================================================================
# STEP 2.1 — Secretion + effector prediction for the Erysiphe necator proteome
# ============================================================================
# Run ONCE on the FULL proteome (~7.5k proteins). The R step
# (effectorp_02_annotate.R) then subsets any WGCNA module by lookup, so you
# never re-run these (slow, license-gated) tools when you change the module pair.
#
# >>> NOT RUN YET — tools are not installed in this environment. <<<
#
# DEPENDENCIES (install before running):
#   * EffectorP 3.0  — fungal effector prediction. FREE.
#         pip install effectorp
#         (or git clone https://github.com/JanaSperschneider/EffectorP-3.0)
#   * SignalP 6.0    — secretion-signal prediction. LICENSE-GATED:
#         Requires a MANUAL academic download (will NOT pip/conda install cleanly):
#         https://services.healthtech.dtu.dk/services/SignalP-6.0/
#         then:  pip install signalp-6-package/ ;  signalp6 -h
#   * seqkit         — to subset FASTA by ID (conda install -c bioconda seqkit)
#   (optional) TMHMM 2.0 / DeepTMHMM to drop membrane proteins before effector calling.
#
# Effectors are by definition SECRETED, so the correct pipeline is:
#   SignalP6 (find secreted) -> EffectorP3 (classify the secreted set).
#
# NOTE ON OUTPUT FORMATS: exact column names differ between tool versions. The R
# parser (effectorp_02_annotate.R) keys on the ID + the prediction-label column;
# if your version differs, check those two columns there.
#
# Run this from the Analysis/ directory:  bash EffectorP/scripts/effectorp_01_predict.sh
set -euo pipefail

PROTEOME="../genome/EnFrame/protein.faa"     # full Erysiphe proteome (locus tags in headers)
OUT="EffectorP/results"
RAW="$OUT/raw_tool_output"                    # all raw tool output kept together, away from curated tables
THREADS=4
mkdir -p "$RAW/signalp6" "$RAW/effectorp"

echo ">> [1/3] SignalP 6.0 on the full proteome (eukaryote model)"
# --format none : write ONLY the prediction table, not the per-protein plot files
# (the default dumps one output_*_plot.txt per protein = thousands of junk files).
signalp6 \
  --fastafile  "$PROTEOME" \
  --organism   eukarya \
  --mode       fast \
  --format     none \
  --output_dir "$RAW/signalp6" \
  --write_procs "$THREADS"
# -> writes $RAW/signalp6/prediction_results.txt
#    cols: 1=ID 2=Prediction(SP/OTHER) 3=OTHER_prob 4=SP_prob 5=CS_position

echo ">> [2/3] Extract secreted proteins"
# IDs whose Prediction is a signal peptide (starts with 'SP').
# SignalP6's ID column keeps the FULL FASTA header (with spaces/description), so take
# only the first token (accession, e.g. KAI6244437.1) to match seqkit's sequence IDs.
awk -F'\t' 'NR>1 && $2 ~ /^SP/ {split($1, a, " "); print a[1]}' \
  "$RAW/signalp6/prediction_results.txt" > "$RAW/secreted_ids.txt"
seqkit grep -f "$RAW/secreted_ids.txt" "$PROTEOME" > "$RAW/secreted.faa"
echo "   secreted proteins: $(wc -l < "$RAW/secreted_ids.txt")"

echo ">> [3/3] EffectorP 3.0 on the secreted set"
# EffectorP 3.0 installed from GitHub at EffectorP/EffectorP-3.0 (bundled WEKA + Java).
# Run via the env python; -f = fungal mode. Must be run from Analysis/ so the relative
# weka-3-8-4/weka.jar path inside the repo resolves.
python EffectorP/EffectorP-3.0/EffectorP.py -f -i "$RAW/secreted.faa" -o "$RAW/effectorp/effectorp_results.txt"
# -> per protein: Prediction = 'Cytoplasmic effector' / 'Apoplastic effector' / 'Non-effector'

echo ">> Done. Next: Rscript EffectorP/scripts/effectorp_02_annotate.R"
