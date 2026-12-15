#!/bin/bash
#SBATCH -J on_fcsgx -p himem -c 32 --mem=700G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/qc_full/fcs_gx/fcs_gx_%j.log
# NCBI FCS-GX contamination screen (report only). DB, image and 700 GB as in rust-assembler-nf; taxid 3885 = P. vulgaris.
# Real /mnt/shared paths: ~/scratch is a symlink that the container cannot follow.
set -euo pipefail
A=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/asm_hap1_scaffolds_final.fa.gz
DB=/mnt/shared/datasets/databases/fcs
O=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/qc_full/fcs_gx
gunzip -c $A > $TMPDIR/OuroNegro_hap1.fa
apptainer exec -B $DB,$O,$TMPDIR $DB/fcs-gx.sif python3 /app/bin/run_gx \
    --fasta $TMPDIR/OuroNegro_hap1.fa --gx-db $DB --tax-id 3885 --out-dir $O
