#!/bin/bash
##Name of Job
#SBATCH --job-name=coverage
##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00
##number of servers used
#SBATCH --nodes=1
##number of allowed tasks per node
#SBATCH --ntasks-per-node=1
##number of cpus used on each server
#SBATCH --cpus-per-task=4
##amount of mem per cpu
##SBATCH --mem-per-cpu=2G
##Which partition standard, all, gpu or bigmem
#SBATCH --partition=all
##direct job to specific node in partition
##SBATCH -w=default-7
##Array
#SBATCH --array=1-250
##Where to write the log file and how to call it
## %j jobnumber %x name, %a for array
#SBATCH -o ../logs/coverage/%x_%j_%a.log

BASED=/mnt/work_data/max/umr
SEEDFILE=${BASED}/samples2.list
SEED=$(awk "NR==$SLURM_ARRAY_TASK_ID" $SEEDFILE | cut -f 1)
WSIZE=100
WD=${BASED}/coverage_bed_${WSIZE}

# echo "***Loading deeptools***"
source ~/miniconda3/etc/profile.d/conda.sh
conda activate /mnt/tools/deeptools

# echo "***Indexing ${SEED}_dedup.bam***"
# samtools index ${BASED}/mark_dup/${SEED}_dedup.bam

echo "***Loading bedtools***"
conda activate /mnt/tools/bedtools

cd ${WD}

echo "***Converting bam to bed***"
samtools view -h -F3340 ../mark_dup/${SEED}_dedup.bam | \
samtools sort -@4 -n | \
bedtools bamtobed -i stdin -bedpe | \
awk 'BEGIN { OFS = "\t"}{if($1==$4 && $2<=$5 && $3<=$6 && $6-$2<=1000 ) print $1,$2,$6,$7,$8,"+"; 
     else if($1==$4 && $2>$5 && $3<=$6 && $6-$5<=1000) print $1,$5,$6,$7,$8,"+"; 
     else if($1==$4 && $2>$5 && $3>$6 && $3-$5<=1000) print $1,$5,$3,$7,$8,"+"; 
     else if($1==$4 && $2<=$5 && $3>$6 && $3-$2<=1000) print $1,$2,$3,$7,$8,"+"}' | \
     grep chr | sort -k1,1 -k2,2n > ${SEED}_redefine.bed
