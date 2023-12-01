#!/bin/bash
##Name of Job
#SBATCH --job-name=mark_dup
##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00
##number of servers used
#SBATCH --nodes=1
##number of allowed tasks per node
#SBATCH --ntasks-per-node=1
##number of cpus used on each server
#SBATCH --cpus-per-task=16
##amount of mem per cpu
##SBATCH --mem-per-cpu=2G
##Which partition standard, all, gpu or bigmem
#SBATCH --partition=all
##direct job to specific node in partition
##SBATCH -w=default-7
##Array
#SBATCH --array=1-250%8
##Where to write the log file and how to call it
## %j jobnumber %x name, %a for array
#SBATCH -o ../logs/mark_dup/%x_%j_%a.log

WD=/mnt/work_data/max/umr

SEEDFILE=${WD}/samples.list
SEED=$(awk "NR==$SLURM_ARRAY_TASK_ID" $SEEDFILE | cut -f 1)

source ~/miniconda3/etc/profile.d/conda.sh
conda activate /mnt/tools/picard

picard MarkDuplicates \
-I ${WD}/map/${SEED}.bam \
-O ${WD}/mark_dup/${SEED}_dedup.bam \
-M ${WD}/mark_dup/${SEED}_dedup.stats \
-ASO coordinate -REMOVE_DUPLICATES true
