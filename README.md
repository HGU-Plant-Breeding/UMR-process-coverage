# UMR-process-coverage
Pipeline for processing UMR Data for differential methylation analysis

## 1. Trimmomatic

Trim Illumina Adapters from raw sequencing reads. The provided script ran on a different server so might require some adjustments.
Pretty much default trimmomatic except this one uses Nextera instead of TruSeq since this is what is used for UMR-seq

```
java -jar trimmomatic.jar PE -threads 12 -phred33 ${SEED}_L003_R1.fastq.gz ${SEED}_H3WGVDSX5_L003_R2.fastq.gz -baseout ${WD}/trim/${SEED}.fq.gz \
ILLUMINACLIP:/mnt/tools/trimmomatic/share/trimmomatic-0.39-2/adapters/NexteraPE-PE.fa:2:30:10:8:true \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

## 2. BWA

Makes ure to index the reference first with

`bwa-mem2 index PN40024.v4.REF.fasta`

Then normal bwa paired end calling. Followed by coordinate sorting to enable deduplication afterwards

```
bwa-mem2 mem -t 8 ${WD}/ref/PN40024.v4.REF.fasta \
${WD}/trim/${SEED}_1P.fq.gz ${WD}/trim/${SEED}_2P.fq.gz | \
samtools sort -@ 4 -o ${WD}/map/${SEED}.bam
```

## 3. Markdup

Use Picard to remove PCR-duplicates from data, based on same mapping coordinates
Maybe unneccesary but I set it to remove PCR-duplicates and not just flag them.
Maybe it makes more sense to call `Mark Duplicates` from within GATK since they are now one toolset

```
picard MarkDuplicates \
-I ${WD}/map/${SEED}.bam \
-O ${WD}/mark_dup/${SEED}_dedup.bam \
-M ${WD}/mark_dup/${SEED}_dedup.stats \
-ASO coordinate -REMOVE_DUPLICATES true
```

## 4. Converting bam to bed
### Remove unpaired, unmapped, PCR-dup, supplementary, secondary

`samtools view -h -F3340 ../mark_dup/${SEED}_dedup.bam`

### sort by coordinate

`samtools sort -@4 -n`

### convert to bed (paired-end)

`bedtools bamtobed -i stdin -bedpe`

### redefine bed

if forward and reverse on the same contig and forward start before reverse start and forward end before reverse end and read-(pair)-length smaller 1000 print contig, forward start, reverse end, name, qual, +
(last three required, always + for forward strand because we don't care)

`awk 'BEGIN { OFS = "\t"}{if($1==$4 && $2<=$5 && $3<=$6 && $6-$2<=1000 ) print $1,$2,$6,$7,$8,"+"; `

else if forward and reverse on the same contig and reverse starts before forward and forward ends before reverse and reverse start and end less than 1kb appart print contig, reverse start, reverse end, name, qual, +

`else if($1==$4 && $2>$5 && $3<=$6 && $6-$5<=1000) print $1,$5,$6,$7,$8,"+"; `

else if forward and reverse on the same contig and reverse starts before forward and forward ends after reverse and forward end and reverse end less then 1kb appart print contig, reverse start, forward end, name, qual, +

`else if($1==$4 && $2>$5 && $3>$6 && $3-$5<=1000) print $1,$5,$3,$7,$8,"+"; `

else if forward and reverse on the same contig and forward starts before reverse and forward ends after reverse and forward end and start less than 1kb appart, print contig, forward start, forward end, name, qual, +

`else if($1==$4 && $2<=$5 && $3>$6 && $3-$2<=1000) print $1,$2,$3,$7,$8,"+"}' | \ `

grep to remove mito and chloro, sort by chromosome and start, write to file

`grep chr | sort -k1,1 -k2,2n > ${SEED}_redefine.bed`

## 5. Merge Beds from all samples and get total coverage across all samples

Concat files and sort by contig and start

`cat ../bedtools/*_redefine.bed | sort --parallel=64 -S 64G -T ./tmp -k1,1 -k2,2n > all_redefine.bed`

use bedtools to get coverage windows that will be pretty small (1-5 bases)

`bedtools genomecov -i all_redefine.bed -g PN40024.v4.REF.size -bga > all_genomecov.bedgraph`

### Make differential coverage windows from pileup of all samples
Only accept windows that have at least 100x coverage across all samples
A bit more sophisitcated would be to set a minor allel frequence of like 5% of all samplesand accept only windows that have a significant coverage in at least the MAF number of samples, but the quick'n'dirty method worked for now

```
ucsc-tools/bigWigToBedGraph bigwig/all_genomecov.bigwig stdout | awk 'BEGIN {OFS="\t"} {if(>=100) print $1,$2,$3,1; else print $1,$2,$3,0}' | ucsc-tools/bedGraphPack stdin stdout > all_genomecov_with0.windows
```

 with removing windows smaller than 50bp
 
```
awk 'BEGIN {OFS= "\t"} {if($4>100) print $1,$2,$3,1}' all_genomecov.bedgraph | ../ucsc-tools/bedGraphPack stdin stdout | awk 'BEGIN {OFS= "\t"} {if($3-$2>50 ) print $0}'
```

 to add 0 windows run
```
awk '{OFS="\t"} {print $0,1}' ../totcov/all_genomecov.windows | bedtools genomecov -i - -g ../../PN40024.v4.REF.size -bga >all_genomecov.windows
```

first bit only necessary if coverage column was removed

Last part requires a `.size` file. This file is 1st column chromosome name, 2nd column length of contig
Easiest to do from the genome fasta itself with `bioawk`

```
bioawk -c fastx '{print $name, length($seq)}' PN40024.v4.REF.fasta
```

## 6. Normalize bedgraphs per sample
Define the normalization factor which ist kind of counts per 10 million to get an int instead of a float

`FAC=$(echo "scale=2;1000000/$(wc -l ../bedtools/${SEED}_redefine.bed| cut -d " " -f1)" | bc)`

Remove mito and chloro by selecting only chr entries, then apply scaling factor

`grep chr ${BASED}/unionbedg/${SEED}_genomecov_cpm.bedgraph | awk -v F=${FAC} 'BEGIN { OFS = "\t"} {print $1,$2,$3,$4/F}' > ${SEED}.bedgraph`

## 7. Set upper and lower coverage limits for each bedgraph

`MEAN=$(cut -f4 ${WD}/${SEED}_genomecov_cpm.bedgraph | gnuplot -e 'stats "-" nooutput; print STATS_mean' 2>&1)`
`CUTOFF=$(echo "scale=2; 2*$MEAN/1" | bc)`
Or the lazy way

`CUTOFF=9`

grep removes mito and chloro windows
First awk command sets every window that has less than 3x coverage to 0
Second awk command sets everything that has more than 2x mean coverage to 2x mean coverage
bedtools groupy combines neighboring windows with the same coverage

```
grep chr ${WD}/${SEED}_genomecov_cpm.bedgraph | \`
	awk -v F=${FAC} 'BEGIN { OFS = "\t"} {if($4<=3*F) print $1,$2,$3,0; else print $1,$2,$3,$4}' | \
	awk -v CO=${CUTOFF} 'BEGIN { OFS = "\t"} {if($4>=CO) print $1,$2,$3,CO; else print $1,$2,$3,int($4)}' | \
	bedGraphPack stdin ${SEED}_filtered_cpm.bedgraph
```
 
## 7.5 Optional for sort of homozygous, heterozygous windows filter into 0 1 2 bins (nver tested, not recommended, hom/het cut-off very random)
`CUTOFF=10`

grep removes mito and chloro windows
awk command sets every window that has less than 3x coverage to 0, every window that has less than 10 to 1 and everything else to 2
bedGraphPack combines neighboring windows with the same coverage

```
grep chr ${WD}/${SEED}_genomecov_cpm.bedgraph | \
	awk -v F=${FAC} -v CO=${CUTOFF} 'BEGIN { OFS = "\t"} {if($4<=3*F) print $1,$2,$3,0; else if($4<CO) print $1,$2,$3,1; else print $1,$2,$3,2}' | \
	bedGraphPack stdin ${WD2}/${SEED}_filtered_cpm_012.bedgraph
```

## 8. Overlay coverage of individual samples on windows defined in 8 to have the same windows for all samples
Collects the counts of of reads in from file b into the windows of a
better than closest as that will match with the closest window even if there is no overlap
`-a` is the sample were the features are grouped into
`-b` is the sample, best use the processed bedfiles (not graphs)
`-wa` write out the a borders
`-c` count occurences of b in a

`bedtools intersect -a ${WD}/all_genomecov.windows -b ${ID}/${SEED}_redefine.bed -wa -c > ${WD}/${SEED}_totalcov.bedgraph`

## 9. Use FPKM like metrics to account for different size of windows
Count number of reads for sample

`R=$(wc -l ${ID}/${SEED}_redefine.bed | cut -d " " -f1)`

If there is any coverage in the window then multiply count by 1 billion and divide by read number multiplied by window size

`awk -v R=${R} 'BEGIN { OFS = "\t"} {if ( (($4*1000000000)/(R*($3-$2)))>1 ) print $1,$2,$3,(($4*1000000000)/(R*($3-$2))); else print $1,$2,$3,0}' ../${SEED}_totalcov.bedgraph > ${WD}/${SEED}_FPKM_01.bedgraph`

## 9.b) Alternatively make a 0 1 Format instead to have a grm like matrix later that can be loaded into plink
```R=$(wc -l ${ID}/${SEED}_redefine.bed | cut -d " " -f1)
awk -v R=${R} 'BEGIN { OFS = "\t"} {if ( (($4*1000000000)/(R*($3-$2)))>1 ) print $1,$2,$3,1; else print $1,$2,$3,0}' ../${SEED}_totalcov.bedgraph > ${WD}/${SEED}_FPKM_01.bedgraph
```

## 10. Collect all the samples into one big matrix now that they are normalized and have the same dimensions across all samples
get names and files from from list. 
"Useful" samples are the ones left over after removing non-Riesling, replicated Rieslings and same Riesling before and after tissue culture

```
NAMES=$(cut -f2 ../make_matrix/useful_samples.txt | tr "\n" " ")
FILES=$(cut -f1 ../make_matrix/useful_samples.txt | sed ':a;N;$!ba;s/\n/_FPKM.bedgraph /g' | sed 's/264/264_FPKM.bedgraph/g')
	
bedtools unionbedg -header -names ${NAMES} \
-g ../../../merged_windows/PN40024.v4.REF.size \
-i ${FILES} > ../make_matrix/all_Ries_no-rep_only_FPKM.bedgraph
```

## 11. Simplify matrix and put it all in a genomic relationship matrix format
```
echo "*****Remove rare windows (minor allele freq 5%)*****"
#Remove Variants that occur in less than 5% of all samples (minor allele frequency)
#per row count columns with 0 and print only the ones that where they occur in less than 95% (217 of 228) of samples
awk '{ zeroes=0; for( i=2; i<NF; i++ ) { if( $i == 0 ) {zeroes++} } if( zeroes < 217 ) { print $0 } }' <(grep -v chrom ${IN}.bedgraph) > ${IN}_maf5.bedgraph
echo "*****concat SNP-name column*****"
#Reformat Bedgraph to get first column in the format chr01:1-2
awk '{printf $1":"$2"-"$3; for (i = 4; i <= 231; i++) printf "\t%s", $i; printf "\n" }' ${IN}_maf5.bedgraph > ${IN}_maf5_rename.bedgraph

echo "*****Make Plink fam-file*****"
#Make fam file for plink from samples list
#Format is Familiy-ID (can't be 0), Sample-ID (can't be 0), Paternal-ID, Maternal-ID (both 0 if not in dataset), Sex (0 unknown), genotype (-9 if none)
awk 'OFS="\t" {print $2,$2,0,0,0,-9}' useful_samples.txt > ${OUT}.fam

echo "*****Make Plink map-file*****"
#Make MAP-File for Plink
#Format is Chromosome, Variant Name, Position in Moragan/centimorgan (0 if unknown), Position on Chromosome
grep -v chrom ${IN}_maf5.bedgraph |cut -f1,2,3 | awk '{print $1,$1":"$2"-"$3,0,$2}' > ${OUT}.map

echo "*****Transpose Matrix*****"
#Transpose reformated matrix
#-t for transpose -l for limits (dimensions of matrix)
module load transpose
transpose -t -l 200000000x200000000 ${IN}_maf5_rename.bedgraph > ${IN}_maf5_rename.matrix

echo "*****Make Plink ped-file*****"
#combine fam and transposed matrix
#improved version that does 01 to AT conversion
CNT=$(echo "$(wc -l ${IN}_maf5_rename.matrix | cut -d " " -f1)-1" | bc)
tail -n ${CNT} ${IN}_maf5_rename.matrix | sed 's/0/A\tA/g' | sed 's/1/T\tT/g' > ${OUT}_pre.ped
paste -d "\t" ${OUT}.fam ${OUT}_pre.ped > ${OUT}.ped

echo "*****Make Plink bed-file*****"
#make plink bed-file
module load plink/1.90
plink --file ${OUT} --allow-extra-chr --map3 --make-bed --out ${OUT}_bed
#maybe try "--chr-set 20 no-xy no-mt" instead of "--allow-extra-chr"

echo "*****Make GRM with GCTA*****"
#GCTA to make GR Matrix
module load gcta
gcta --bfile ${OUT}_bed --make-grm-gz --out ${OUT}_grm --thread-num 32

#technically plink can also compute GRMs but gcta can be parallelized and seems to apply filtering for low data in samples
#plink --file Ries_umr --allow-extra-chr --make-grm-gz --out test
#--bfile would allow loading the bed file generated in the first plink command else it will recalculate it anyways
```
