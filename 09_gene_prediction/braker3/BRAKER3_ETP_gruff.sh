#!/bin/bash
#SBATCH -c 24
#SBATCH --mem 124G
#SBATCH --partition=himem
#SBATCH -D /mnt/shared/scratch/awebb/private

# variables
infile=$1
prefix=$2
proteins=$3
bamfile=$4
outdir=$5

# that script runs BRAKER3, i.e protein- and transcriptome prediction combined
# export path to singularity container:
# make bam-file with hisat2 and -dta flag set

export BRAKER_SIF=/mnt/apps/users/awebb//braker3.sif

singularity exec -B $PWD:$PWD,/mnt/apps/users/awebb/:/mnt/apps/users/awebb/ /mnt/apps/users/awebb/braker3.sif braker.pl \
--genome=$infile \
--gff3 \
--threads 24 \
--species=$prefix \
--prot_seq=$proteins \
--AUGUSTUS_ab_initio \
--filterOutShort \
--bam=$bamfile \
--AUGUSTUS_CONFIG_PATH=/mnt/apps/users/awebb/augustus_config \
--workingdir=$outdir

# RNA_ID=$4	# name-stem of RNA-seq file(s) to predict with, e.g. from mysample_1.fastq and mysample_2.fastq, for the read pair, "mysample" needs entering here
# RNA_dir=$5	# directory where files mysample_1.fastq and mysample_2.fastq live
