#!/usr/bin/env bash
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --job-name=on_cram
#SBATCH --output=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/logs/%x_%j.out
#
# sanger-tol/genomeassembly takes Hi-C as CRAM only (see E2 prep_cram.sh), so convert the
# delivered paired FASTQ once with samtools import.
set -euo pipefail
SIF=/mnt/apps/users/jnprice/apptainer_cache/depot.galaxyproject.org-singularity-samtools-1.21--h50ea8bc_0.img
run() { apptainer exec -B /mnt/archive -B /mnt/shared/scratch -B /mnt/apps "$SIF" "$@"; }
OUT=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/hic_cram/OuroNegro_hic.cram
run samtools import -@ $SLURM_CPUS_PER_TASK \
    -1 /path/to/sequencing_delivery/Pvulgaris_OuroNegro/customer_delivery_dir/hic-ph2-redo_hic_r1.fastq.gz \
    -2 /path/to/sequencing_delivery/Pvulgaris_OuroNegro/customer_delivery_dir/hic-ph2-redo_hic_r2.fastq.gz \
    --output-fmt cram -o "$OUT"
run samtools index "$OUT"
echo "records: $(run samtools view -c -@ 4 "$OUT")"
