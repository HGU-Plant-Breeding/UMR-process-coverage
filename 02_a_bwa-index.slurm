#!/bin/bash
##Name of Job
#SBATCH --job-name=bwa-index

##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00

##number of servers used
#SBATCH --nodes=1

##number of cpus used on each server
#SBATCH --cpus-per-task=8

##Which partition standard, default, gpu or bigmem
#SBATCH --partition=standard

##direct job to specific node in partition
##SBATCH -w=default-7

##Where to write the log file and how to call it
## %j jobnumber %x name
#SBATCH -o ../logs/%x_%j.log

WD=/mnt/work_data/max/umr/ref

source ~/miniconda3/etc/profile.d/conda.sh
conda activate /mnt/tools/bwa

cd ${WD}

bwa-mem2 index PN40024.v4.REF.fasta
