#!/bin/bash --login
#SBATCH --job-name=fastp_new
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/fastp_%j.log

# this script is first step of trimming and qc of raw DIR
# fastp is used for this

script_dir=$SLURM_SUBMIT_DIR
#script_dir=$(dirname "$0")
source "$script_dir/config.yaml"

# setting the conda env
source ~/miniconda3/bin/activate   # edit to your conda install

# this has fastp
conda activate variants

# making directory for cleaned reads
mkdir -p ${DIR}/cleaned_files
mkdir -p ${DIR}/cleaned_files/qc

# loading the samples list
list=$(cat ${LIST})

for file in ${list};
do
    R1=$(ls ${RAW_FILES}/${file}_S*_L*_R1_001.fastq.gz)
    R2=$(ls ${RAW_FILES}/${file}_S*_L*_R2_001.fastq.gz)

    fastp -i ${R1} -I ${R2} \
          -o ${DIR}/cleaned_files/${file}_R1.fastq \
          -O ${DIR}/cleaned_files/${file}_R2.fastq \
          -w ${THREADS} \
          --failed_out ${DIR}/cleaned_files/${file}_fail.fq \
          -j ${DIR}/cleaned_files/qc/${file}_fastp.json \
          -h ${DIR}/cleaned_files/qc/${file}_fastp.html \
          --detect_adapter_for_pe \
          --dont_overwrite
done

echo "done cleaning files"


# runnning FastQC again to get more details on the DIR after filtering
# fastp does give info but fastqc gives detailed info

#loading required modules
module load FastQC/0.12.1-Java-11

# making dir with fastp_qc
mkdir -p ${DIR}/fastQC/fastp_qc

cd ${DIR}/cleaned_files

# running fastQC
fastqc *.fastq -o ${DIR}/fastQC/fastp_qc -t ${THREADS}


echo "done with fastwc on fastp files"


