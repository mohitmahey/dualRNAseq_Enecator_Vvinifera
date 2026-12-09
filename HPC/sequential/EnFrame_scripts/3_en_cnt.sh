#!/bin/bash
# featureCounts for EnFrame BAMs
script_dir=$SLURM_SUBMIT_DIR
#script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/en_config.yaml"
# Variables from config:
#   THREADS    = 16                                               number of CPUs
#   LIST       = samples.list                                     60 sample base names, one per line
#   EN_BAM     = sequential/mildew_bams_sequential/               sorted BAMs from 2_en_aln.sh, one per sample
#   EN_GTF     = genome/EnFrame/genomic.gtf                       EnFrame gene annotation
#   EN_COUNTS  = sequential/mildew_counts_sequential.txt          featureCounts output: gene × sample count matrix

source ~/miniconda3/bin/activate   # edit to your conda install
conda activate rna_seq

list=$(cat ${LIST})  # all 60 sample base names read from samples.list
bam_files=""         # space-separated list of BAM paths built up below; passed to featureCounts
for sample in ${list}; do
    bam_files+="${EN_BAM}/${sample}.bam "
done

# -C, If specified, the chimeric fragments (those fragments that have their two ends aligned to different chromosomes) will NOT be
# counted
echo "[$(date)] Running featureCounts — EnFrame"
featureCounts -p --countReadPairs -C  \
              -T ${THREADS} -t exon -g gene_id \
              -a ${EN_GTF} \
              -o ${EN_COUNTS} \
              ${bam_files}
echo "[$(date)] Done — ${EN_COUNTS}"
