#!/bin/bash
# Build STAR index for Erysiphe necator (EnFrame)

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/en_config.yaml"
# Variables from config:
#   THREADS    = 16                                          number of CPUs
#   EN_GENOME  = genome/EnFrame/ErySe_genome.fasta           E. necator EnFRAME01 genome FASTA
#   EN_GTF     = genome/EnFrame/genomic.gtf                  EnFrame gene annotation
#   EN_IDX     = genome/star_index_enframe/                  STAR index output directory

module purge
module load STAR/2.7.11b-GCC-13.2.0

mkdir -p ${EN_IDX}

echo "[$(date)] Building EnFrame STAR index"
STAR --runThreadN ${THREADS} \
     --runMode genomeGenerate \
     --genomeDir ${EN_IDX} \
     --genomeFastaFiles ${EN_GENOME} \
     --sjdbGTFfile ${EN_GTF} \
     --genomeSAindexNbases 12
echo "[$(date)] EnFrame index done"
