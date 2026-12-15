#!/usr/bin/env bash
#SBATCH --partition=long
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --job-name=on_stol
#SBATCH --output=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/logs/%x_%j.out
#
# Ouro Negro assembly: sanger-tol/genomeassembly 1.0.1. Extra args pass through (e.g. -resume).
# Run with RUN=full (inputs/*_full.yaml, results_full/, launch_full/). The 26x trial inputs and outputs were deleted on 2026-10-23.
# BUSCO gets this dir as --download_path and reads <dir>/lineages/<lineage>; busco_db/lineages links to busco_lineages/.
set -euo pipefail
T=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial
X=${RUN:+_$RUN}
mkdir -p "$T/launch$X" "$T/results$X" && cd "$T/launch$X"
export NXF_VER=26.04.6
export NXF_OPTS='-Xms1g -Xmx4g'
export NXF_APPTAINER_CACHEDIR=/mnt/apps/users/jnprice/apptainer_cache
export APPTAINER_CACHEDIR=$NXF_APPTAINER_CACHEDIR
conda run --no-capture-output -n nextflow nextflow \
    -log "$T/results$X/nextflow.log" \
    run sanger-tol/genomeassembly -r 1.0.1 \
    -profile apptainer \
    -ansi-log false \
    -work-dir /mnt/shared/scratch/jnprice/nextflow-work/ouronegro_stol$X \
    -c "$T/site.config" \
    --genomic_data "$T/inputs/genomic$X.yaml" \
    --assembly_specs "$T/inputs/spec$X.yaml" \
    --busco_lineage fabales_odb12 \
    --busco_lineage_directory "$T/busco_db" \
    --outdir "$T/results$X" \
    "$@"
