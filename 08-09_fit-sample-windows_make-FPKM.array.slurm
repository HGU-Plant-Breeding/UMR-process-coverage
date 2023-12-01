#!/bin/bash
##Name of Job
#SBATCH --job-name=totcov_windows
##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00
##number of servers used
#SBATCH --nodes=1
##number of allowed tasks per node
#SBATCH --ntasks-per-node=1
##number of cpus used on each server
#SBATCH --cpus-per-task=2
##amount of mem per cpu
##SBATCH --mem-per-cpu=2G
##Which partition standard, all, gpu or bigmem
#SBATCH --partition=standard
##Array
#SBATCH --array=1-248
##Where to write the log file and how to call it
## %j jobnumber %x name, %a for array
#SBATCH -o ../log/totcov_windows/%x_%j_%a.log

BASED=/mnt/data/max/umr
ID=${BASED}/bedtools
WD=${BASED}/new_windows/totcov_with0
SEEDFILE=${BASED}/samples.list
SEED=$(awk "NR==$SLURM_ARRAY_TASK_ID" $SEEDFILE)

cd ${WD}

# collects the counts of of reads in from file b into the windows of a
# better than closest as that will match with the closest window even if there is no overlap
# -a is the sample were the fetures are grouped into
# -b is the sample, best use the processed bedfiles (not graphs)
# -wa write out the a borders
# -c count occurences of b in a
#bedtools intersect -a ${WD}/all_genomecov.windows -b ${ID}/${SEED}_redefine.bed -wa -c > ${WD}/${SEED}_totalcov.bedgraph

R=$(wc -l ${ID}/${SEED}_redefine.bed | cut -d " " -f1)
#calculate FPKM for each window and if FPKM>1 safe as 1 else 0
awk -v R=${R} 'BEGIN { OFS = "\t"} {if ( (($5*1000000000)/(R*($3-$2)))>1 ) print $1,$2,$3,1; else print $1,$2,$3,0}' ${WD}/${SEED}_totalcov.bedgraph > ${WD}/translate/${SEED}_FPKM_01.bedgraph
#calculate FPKM for each window and if FPKM > safe the FPKM-value else 0
awk -v R=${R} 'BEGIN { OFS = "\t"} {if ( (($5*1000000000)/(R*($3-$2)))>1 ) print $1,$2,$3,(($5*1000000000)/(R*($3-$2))); else print $1,$2,$3,0}' ${WD}/${SEED}_totalcov.bedgraph > ${WD}/FPKM_only/${SEED}_FPKM.bedgraph
