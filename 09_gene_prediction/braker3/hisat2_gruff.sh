#!/bin/bash
#SBATCH -c 48
#SBATCH --mem=240G
#SBATCH --partition=himem
#SBATCH -D /mnt/shared/scratch/awebb/private

index=$1 # hisat2 index, /path/basename
R1=$2
R2=$3
sample=$4 # sample name, no directory, etc
outdir=$5	# path to output dir

# aligns, sorts and indexes RNA-seq reads with hisat2, splice-aware short-read aligner
# good for feeding to BRAKER with dta option

hisat2 \
-p 48\
-x $index \
--dta \
-1 $R1 \
-2 $R2 | samtools sort -@ 48 -o ${outdir}/${sample}.sorted.bam -T ${outdir}/${sample}_tmp -

samtools index -@ 48 ${outdir}/${sample}.sorted.bam

