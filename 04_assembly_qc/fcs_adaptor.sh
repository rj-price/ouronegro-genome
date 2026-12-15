#!/bin/bash
#SBATCH -J on_fcsadapt -p short -c 8 --mem=32G -t 6:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/qc_full/fcs_adaptor/fcs_adaptor_%j.log
# NCBI FCS-adaptor screen for adapter/vector sequence (report only). --euk = eukaryote rules.
# Real /mnt/shared paths: ~/scratch is a symlink that the container cannot follow.
set -euo pipefail
A=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/asm_hap1_scaffolds_final.fa.gz
O=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/qc_full/fcs_adaptor
gunzip -c $A > $TMPDIR/OuroNegro_hap1.fa
apptainer exec -B $O,$TMPDIR /mnt/apps/users/jnprice/containers/fcs-adaptor_0.5.5.sif \
    /app/fcs/bin/av_screen_x -o $O --euk $TMPDIR/OuroNegro_hap1.fa
