#!/bin/bash
#SBATCH -J on_miniprot -p short -c 16 --mem=32G
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/logs/%x_%j.out
# Project Anne's curated NLR proteins (six genomes) onto OuroNegro v1; same settings as bean_nlr Phase A2.
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/annotation
B=/mnt/apps/users/jnprice/conda/envs/bean_nlr/bin
$B/miniprot -t 16 -d nlr_eval/OuroNegro_v1.mpi genome/OuroNegro_v1.fa
$B/miniprot -t 16 --gff --outn 100 --outs 0.5 -p 0.5 nlr_eval/OuroNegro_v1.mpi nlr_eval/panel_curated6.faa > nlr_eval/projections.gff
/mnt/apps/users/jnprice/conda/envs/evm/bin/gffread abinitio/oriongeno/OuroNegro_oriongeno.gtf -o abinitio/oriongeno/OuroNegro_oriongeno.gff3
