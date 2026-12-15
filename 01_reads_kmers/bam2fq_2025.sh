#!/bin/bash
#SBATCH -J on_bam2fq
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -o /home/jnprice/scratch/private/ouronegro/raw_2025_full/bam2fq_%j.log
# MD5-check the full 2025 Revio BAM and convert it to FASTQ.
set -euo pipefail
D=/path/to/sequencing_delivery/Pvulgaris_OuroNegro/Pvulgaris_OuroNegro_HiFi_20251013
O=/home/jnprice/scratch/private/ouronegro/raw_2025_full
cd $D
( md5sum -c MD5_bam.txt; md5sum -c MD5_fastq.zip.txt ) > $O/md5_check.txt 2>&1 &
conda run --no-capture-output -n ont_assembly samtools fastq -@ 6 -c 6 -0 $O/m84105_251006_115952_s1.hifi.fastq.gz m84105_251006_115952_s1_exported.bam
wait
cat $O/md5_check.txt
conda run --no-capture-output -n illumina_assembly seqkit stats -a -T -j 4 $O/m84105_251006_115952_s1.hifi.fastq.gz | tee $O/seqkit_stats.tsv
