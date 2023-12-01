#!/bin/bash
##Name of Job
#SBATCH --job-name=bedtools_genomecov

##maximum run time, can be left out since there is no time limit defined on the cluster
##SBATCH --time=1:00:00

##number of servers used
#SBATCH --nodes=1

##number of cpus used on each server
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=2

##Which partition standard, default, gpu or bigmem
#SBATCH --partition=standard

##Where to write the log file and how to call it
## %j jobnumber %x name
#SBATCH -o ../log/%x_%j.log

WD=/mnt/data/max/umr/merged_windows
cd ${WD}

cat ../bedtools/*_redefine.bed | sort --parallel=64 -S 64G -T ./tmp -k1,1 -k2,2n > all_redefine.bed

module load bedtools
bedtools genomecov -i all_redefine.bed -g PN40024.v4.REF.size -bga > all_genomecov.bedgraph

module load bioawk
bioawk -c fastx '{print $name, length($seq)}' PN40024.v4.REF.fasta > PN40024.v4.REF.size

module load ucsc-tools
awk 'BEGIN {OFS="\t"} {if($4>=100) print $1,$2,$3,1}' | ucsc-tools/bedGraphPack stdin stdout | \
awk 'BEGIN {OFS= "\t"} {if($3-$2>50 ) print $0}' | \
awk '{OFS="\t"} {print $0,1}' ../totcov/all_genomecov.windows | \
bedtools genomecov -i - -g ../../PN40024.v4.REF.size -bga >all_genomecov.windows > all_genomecov_with0.windows

