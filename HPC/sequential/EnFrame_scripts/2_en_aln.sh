#!/bin/bash
# Align Chardonnay-unmapped reads to EnFrame (E. necator)

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/en_config.yaml"
# Variables from config:
#   THREADS      = 16                                             number of CPUs
#   LIST         = samples.list                                   60 sample base names, one per line
#   EN_IDX       = genome/star_index_enframe/                     EnFrame STAR index
#   VI_UNMAPPED  = sequential/unmapped_vi/                        reads that did NOT map to Chardonnay (input here)
#   EN_ALN       = sequential/mildew_star_alignments_sequential/  raw STAR output (per-sample subdirs)
#   EN_BAM       = sequential/mildew_bams_sequential/             final sorted + indexed BAMs

module purge
module load STAR/2.7.11b-GCC-13.2.0
module load SAMtools/1.19.2-GCC-13.2.0

mkdir -p ${EN_ALN} ${EN_BAM}

list=$(cat ${LIST})  # all 60 sample base names read from samples.list
for sample in ${list}; do
    echo "[$(date)] Aligning ${sample} unmapped reads → EnFrame"

    STAR --runThreadN ${THREADS} \
         --genomeDir ${EN_IDX} \
         --readFilesIn ${VI_UNMAPPED}/${sample}_R1.fastq \
                       ${VI_UNMAPPED}/${sample}_R2.fastq \
         --outFileNamePrefix ${EN_ALN}/${sample}_ \
         --outSAMtype BAM SortedByCoordinate \
         --outSAMattributes NH HI AS NM MD

    mv ${EN_ALN}/${sample}_Aligned.sortedByCoord.out.bam ${EN_BAM}/${sample}.bam
    samtools index -@ ${THREADS} ${EN_BAM}/${sample}.bam

    echo "[$(date)] Done ${sample}"
done
