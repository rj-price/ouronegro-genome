#!/bin/bash
#SBATCH -J on_figS3 -p short -c 8 --mem=32G -t 02:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/manuscript/figures/logs/figS3_%j.out
# Supplementary Fig. S3: Merqury copy-number spectrum of curated v1 with the x-axis cut at 200x. Same container
# and k31 FastK read table (both HiFi runs) as assembly_trial/curation/qc_v1.sh, so the numbers match its
# QV/completeness. -k keeps the plotting data (.cni) so the plot can be redrawn without recounting:
#   apptainer exec -B /mnt/shared $IMG CNplot -X<max> -f [-pdf] out/FigS3_merqury_cn.cni
set -euo pipefail
F=/mnt/shared/scratch/jnprice/private/ouronegro/manuscript/figures
ASM=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/curation/v1/OuroNegro_v1.fa
KT=/mnt/shared/scratch/jnprice/nextflow-work/ouronegro_stol_full/d1/376629554a04da7be6caf5879ac74a/OuroNegro.pacbio_hifi.k31.ktab
IMG=/mnt/apps/users/jnprice/apptainer_cache/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-56-56641ad3d1130e668134edc752fdf0bed1cc31da3b3d74730aa6edf40527493a-data.img
cd $F/out
apptainer exec -B /mnt/shared $IMG CNplot -v -k -X200 -f -T$SLURM_CPUS_PER_TASK $KT $ASM FigS3_merqury_cn
apptainer exec -B /mnt/shared $IMG CNplot -v -X200 -f -pdf FigS3_merqury_cn.cni
ls -la FigS3_merqury_cn*
