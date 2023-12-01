#!/bin/bash
##Name of Job
#SBATCH --job-name=filter-bedgraph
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
#SBATCH -o ../log/filter-bedgraph/%x_%j_%a.log

BASED=/mnt/data/max/umr
WD=${BASED}/filter-bedgraph
SEEDFILE=${BASED}/samples.list
SEED=$(awk "NR==$SLURM_ARRAY_TASK_ID" $SEEDFILE)

# echo "***Loading bedtools***"
module load bedtools ucsc-tools

cd ${WD}

echo "***Calculating genomecov***"
FAC=$(echo "scale=2;10000000/$(wc -l ${BASED}/bedtools/${SEED}_redefine.bed| cut -d " " -f1)" | bc)
bedtools genomecov \
        -i ${BASED}/bedtools/${SEED}_redefine.bed \
        -g ${BASED}/PN40024.v4.REF.size \
        -bga -scale ${FAC} \
        > ${SEED}_genomecov_cpm.bedgraph

echo "***Filtering genomecov bedgraph***"
MEAN=$(cut -f4 ${WD}/${SEED}_genomecov_cpm.bedgraph | gnuplot -e 'stats "-" nooutput; print STATS_mean' 2>&1)
#CUTOFF=$(echo "scale=2; 2*$MEAN/1" | bc)
CUTOFF=9
### grep removes mito and chloro windows
### First awk command sets every window that has less than 3x coverage to 0
### Second awk command sets everything that has more than 2x mean coverage to 2x mean coverage
### bedtools groupy combines neighboring windows with the same coverage
grep chr ${WD}/${SEED}_genomecov_cpm.bedgraph | \
        awk -v F=${FAC} 'BEGIN { OFS = "\t"} {if($4<=3*F) print $1,$2,$3,0; else print $1,$2,$3,$4}' | \
        awk -v CO=${CUTOFF} 'BEGIN { OFS = "\t"} {if($4>=CO) print $1,$2,$3,CO; else print $1,$2,$3,int($4)}' | \
        bedGraphPack stdin ${SEED}_filtered_cpm.bedgraph
