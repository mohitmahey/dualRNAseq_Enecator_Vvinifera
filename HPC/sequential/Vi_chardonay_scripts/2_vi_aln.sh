#!/bin/bash
# Align reads to Chardonnay; unmapped pairs written to VI_UNMAPPED/ for EnFrame step

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/0_vi_cfg.yaml"
# Variables from config:
#   THREADS      = 16                                             number of CPUs
#   LIST         = samples.list                                   60 sample base names, one per line
#   DIR          = /path/to/Ery_grapes_host_pathogen   project root
#   VI_IDX       = genome/star_index_vi/                          Chardonnay STAR index
#   VI_ALN       = sequential/star_alignments_vi/                 raw STAR output (per-sample subdirs)
#   VI_BAM       = sequential/sorted_vi_transcripts/              final sorted + indexed BAMs
#   VI_UNMAPPED  = sequential/unmapped_vi/                        reads that did not map to Chardonnay → input for EnFrame step

module purge
module load STAR/2.7.11b-GCC-13.2.0
module load SAMtools/1.19.2-GCC-13.2.0

mkdir -p ${VI_ALN} ${VI_BAM} ${VI_UNMAPPED}

list=$(cat ${LIST})  # all 60 sample base names read from samples.list
for sample in ${list}; do
    echo "[$(date)] Aligning ${sample} → Chardonnay"

    STAR --runThreadN ${THREADS} \
         --genomeDir ${VI_IDX} \
         --readFilesIn ${DIR}/cleaned_files/${sample}_R1.fastq \
                       ${DIR}/cleaned_files/${sample}_R2.fastq \
         --outFileNamePrefix ${VI_ALN}/${sample}_ \
         --outSAMtype BAM SortedByCoordinate \
         --outSAMattributes NH HI AS NM MD \
         --outReadsUnmapped Fastx

    # move BAM to final location
    mv ${VI_ALN}/${sample}_Aligned.sortedByCoord.out.bam ${VI_BAM}/${sample}.bam
    samtools index -@ ${THREADS} ${VI_BAM}/${sample}.bam

    # rename unmapped mates to .fastq for EnFrame step
    mv ${VI_ALN}/${sample}_Unmapped.out.mate1 ${VI_UNMAPPED}/${sample}_R1.fastq
    mv ${VI_ALN}/${sample}_Unmapped.out.mate2 ${VI_UNMAPPED}/${sample}_R2.fastq

    echo "[$(date)] Done ${sample}"
done
