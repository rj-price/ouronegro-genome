#!/bin/bash
#SBATCH -J on_oatk -p medium -c 32 --mem=80G -t 24:00:00
#SBATCH -a 0-2
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/logs/%x_%A_%a.out
# Organelle assembly from pooled HiFi with oatk 1.0 (env oatk), OatkDB v20230921 embryophyta HMMs.
# Sweep of minimum k-mer coverage (-c). Nuclear 1001-mer coverage is about 33x and mito read depth about 144x,
# so -c must sit above nuclear repeats but below mitochondrial coverage.
set -euo pipefail
BASE=/mnt/shared/scratch/jnprice/private/ouronegro
DB=$BASE/organelles/OatkDB/v20230921
CS=(60 100 150)
C=${CS[$SLURM_ARRAY_TASK_ID]}
OUT=$BASE/organelles/oatk_c$C
mkdir -p $OUT
conda run --no-capture-output -n oatk oatk -k 1001 -c $C -t $SLURM_CPUS_PER_TASK \
    -m $DB/embryophyta_mito.fam -p $DB/embryophyta_pltd.fam -T $OUT/tmp -o $OUT/OuroNegro \
    $BASE/raw_2025_full/m84105_251006_115952_s1.hifi.fastq.gz $BASE/raw_2026/SDahale_S1.fastq.gz
