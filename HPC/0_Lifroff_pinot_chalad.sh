#!/bin/bash

# lift gene annotations from Pinot Noir (reference) to Chardonnay (target)
# using Liftoff; Chardonnay has no GFF so this is required before alignment

DIR="/path/to/Ery_grapes_host_pathogen"

PINOT_GENOME="${DIR}/genome/ViViti_pinot/ViViti_pinot.fna"
PINOT_GFF="${DIR}/genome/ViViti_pinot/genomic.gff"
CHARDONNAY_GENOME="${DIR}/genome/ViVini_chardnay/ViVini_chardnay_hap1.fna"

LIFTOFF_OUT="${DIR}/genome/ViVini_chardnay/ViVini_chardnay_liftoff.gff"
LIFTOFF_UNMAPPED="${DIR}/genome/ViVini_chardnay/liftoff_unmapped.txt"
LIFTOFF_INTERMEDIATE="${DIR}/genome/ViVini_chardnay/liftoff_intermediate"

THREADS=16

# setting the conda env
source ~/miniconda3/bin/activate   # edit to your conda install
conda activate liftoff

mkdir -p "${LIFTOFF_INTERMEDIATE}"

echo "Starting Liftoff: Pinot Noir → Chardonnay"
echo "Target:    ${CHARDONNAY_GENOME}"
echo "Reference: ${PINOT_GENOME}"
echo "GFF:       ${PINOT_GFF}"
echo "Output:    ${LIFTOFF_OUT}"

liftoff \
    -g "${PINOT_GFF}" \
    -o "${LIFTOFF_OUT}" \
    -u "${LIFTOFF_UNMAPPED}" \
    -dir "${LIFTOFF_INTERMEDIATE}" \
    -p "${THREADS}" \
    -exclude_partial \
    "${CHARDONNAY_GENOME}" \
    "${PINOT_GENOME}"

echo "Liftoff done. Output: ${LIFTOFF_OUT}"
echo "Unmapped features: ${LIFTOFF_UNMAPPED}"
