#!/bin/bash
#SBATCH -J on_barrnap -p medium -c 16 --mem=16G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/centromeres/logs/%x_%j.out
# Nuclear rRNA genes (45S, 5S) on v1, to place the rDNA arrays.
set -euo pipefail
conda run --no-capture-output -n extract_its barrnap --kingdom euk --threads 16 \
  /home/jnprice/scratch/private/ouronegro/annotation/genome/OuroNegro_v1.fa > /home/jnprice/scratch/private/ouronegro/annotation/centromeres/rrna_euk.gff3
