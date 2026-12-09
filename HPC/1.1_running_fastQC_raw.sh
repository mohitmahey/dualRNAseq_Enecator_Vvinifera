#!/bin/bash

# running the fastQC to look into the quality fo the raw DIR
# before trimming and filtering with fastp

#loading required modules
module load FastQC/0.12.1-Java-11
script_dir=$(dirname "$0")
source "$script_dir/config.yaml"

# changing into the raw_DIR dir
cd ${RAW_FILES}

# making dir to store fastWC results
mkdir ${DIR}/fastQC
mkdir ${DIR}/fastQC/fastqc_raw

# running fastQC
fastqc *.gz -o ${DIR}/fastQC/fastqc_raw -t 24


