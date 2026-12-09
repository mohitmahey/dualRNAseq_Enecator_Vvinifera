#!/bin/bash
# featureCounts for Chardonnay BAMs
script_dir=$SLURM_SUBMIT_DIR
#script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/0_vi_cfg.yaml"
# Variables from config:
#   THREADS    = 16                                               number of CPUs
#   LIST       = samples.list                                     60 sample base names, one per line
#   VI_BAM     = sequential/sorted_vi_transcripts/                sorted BAMs from 2_vi_aln.sh, one per sample
#   VI_GTF     = genome/ViVini_chardnay/ViVini_chardnay_liftoff.gtf Chardonnay gene annotation (Liftoff)
#   VI_COUNTS  = sequential/raw_counts_vi.txt                     featureCounts output: gene × sample count matrix

source ~/miniconda3/bin/activate   # edit to your conda install
conda activate rna_seq

list=$(cat ${LIST})  # all 60 sample base names read from samples.list
bam_files=""         # space-separated list of BAM paths built up below; passed to featureCounts
for sample in ${list}; do
    bam_files+="${VI_BAM}/${sample}.bam "
done
# -C, If specified, the chimeric fragments (those fragments that have
#their two ends aligned to different chromosomes) will NOT be counted
echo "[$(date)] Running featureCounts — Chardonnay"
featureCounts -p --countReadPairs -C \
              -T ${THREADS} -t exon -g gene_id \
              -a ${VI_GTF} \
              -o ${VI_COUNTS} \
              ${bam_files}
echo "[$(date)] Done — ${VI_COUNTS}"
