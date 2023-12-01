#!/bin/bash
##Name of Job
#SBATCH --job-name=trimmomatic
##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00
##number of servers used
#SBATCH --nodes=1
##number of allowed tasks per node
#SBATCH --ntasks-per-node=2
##number of cpus used on each server
#SBATCH --cpus-per-task=8
##Which partition standard, all, gpu or bigmem
#SBATCH --partition=standard
##direct job to specific node in partition
##SBATCH -w=default-7
##Array
#SBATCH --array=1-250%25
##Where to write the log file and how to call it
## %j jobnumber %x name, %a for array
#SBATCH -o ../logs/%x_%j_%a.log

WD=/mnt/work_data/max/umr
ID=/mnt/raw_data/data/grape-264-UMR-seq/

SEEDFILE=${WD}/samples.list
SEED=$(awk "NR==$SLURM_ARRAY_TASK_ID" $SEEDFILE | cut -f 1)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate /mnt/tools/trimmomatic

echo "***Sample is ${SEED}***"
echo "***running trimmomatic***"
java -jar /mnt/tools/trimmomatic/share/trimmomatic-0.39-2/trimmomatic.jar PE -threads 12 -phred33 \
${ID}/Grape_${SEED}_H3WGVDSX5_*_L003_R1.fastq.gz ${ID}/Grape_${SEED}_H3WGVDSX5_*_L003_R2.fastq.gz -baseout ${WD}/trim/${SEED}.fq.gz \
ILLUMINACLIP:/mnt/tools/trimmomatic/share/trimmomatic-0.39-2/adapters/NexteraPE-PE.fa:2:30:10:8:true \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
