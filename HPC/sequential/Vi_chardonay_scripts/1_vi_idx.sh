#!/bin/bash
# Build STAR index for Vitis vinifera (Chardonnay)

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$script_dir/0_vi_cfg.yaml"
# Variables from config:
#   THREADS    = 16                                            number of CPUs
#   VI_GENOME  = genome/ViVini_chardnay/ViVini_chardnay_hap1.fna   Chardonnay genome FASTA
#   VI_GTF     = genome/ViVini_chardnay/ViVini_chardnay_liftoff.gtf Chardonnay gene annotation (Liftoff)
#   VI_IDX     = genome/star_index_vi/                         STAR index output directory

module purge
module load STAR/2.7.11b-GCC-13.2.0

mkdir -p ${VI_IDX}

echo "[$(date)] Building Chardonnay STAR index"
STAR --runThreadN ${THREADS} \
     --runMode genomeGenerate \
     --genomeDir ${VI_IDX} \
     --genomeFastaFiles ${VI_GENOME} \
     --sjdbGTFfile ${VI_GTF} \
     --genomeSAindexNbases 13
echo "[$(date)] Chardonnay index done"
