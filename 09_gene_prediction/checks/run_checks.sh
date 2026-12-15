#!/bin/bash
#SBATCH -J on_checks -p short -c 1 --mem=8G -t 1:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/ncbi_uploads/logs/%x_%j.out
set -euo pipefail
D=/mnt/shared/scratch/jnprice/private/ouronegro
F=$D/annotation/merge/final_hx
python3 $D/ncbi_uploads/checks/check_genes.py $F/OuroNegro_v1.genes.gff3 $D/annotation/genome/OuroNegro_v1.fa $F/OuroNegro_v1.proteins.fa
