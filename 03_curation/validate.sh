#!/bin/bash
#SBATCH -J on_curval -p short -c 8 --mem=32G -t 2:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/curation/v1/validate_%j.log
# Check curated v1: stats, telomeres (same settings as qc_full) (Rattler collinearity: ref_compare/align.sh)
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/curation/v1
B=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin
BIN=/home/jnprice/pipelines/rust-assembler-nf/bin
$B/samtools faidx OuroNegro_v1.fa
/mnt/apps/users/jnprice/conda/envs/illumina_assembly/bin/seqkit stats -a -T OuroNegro_v1.fa > OuroNegro_v1.stats.tsv
python3 -I $BIN/telomere_scan.py OuroNegro_v1.fa --assembly-id OuroNegro_v1 --motif TTTAGGG \
    --min-units 3 --interstitial-min-units 20 --end-window 10000 --arrays telomere_arrays.tsv --out telomeres.json
