#!/bin/bash
#SBATCH -J org_annot -p short -c 4 --mem=8G -t 2:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/logs/%x_%j.out
# Rotate both organelles to the NCBI reference start, then lift the reference annotation over with Liftoff.
set -euo pipefail
O=/mnt/shared/scratch/jnprice/private/ouronegro/organelles
export PATH=/mnt/apps/users/jnprice/conda/envs/liftoff/bin:/mnt/apps/users/jnprice/conda/envs/bean_nlr/bin:$PATH
cd $O
python3 rotate.py final/OuroNegro_chloroplast.fa ref/NC_009259.1.fa annot/OuroNegro_cp.fa OuroNegro_cp
python3 rotate.py final/OuroNegro_mitochondrion.fa ref/NC_045135.1.fa annot/OuroNegro_mt.fa OuroNegro_mt
cd annot
for p in "cp NC_009259.1" "mt NC_045135.1"; do set -- $p
  liftoff -g ../ref/$2.gff3 -o OuroNegro_$1.liftoff.gff3 -u OuroNegro_$1.unmapped.txt -dir lo_$1 -copies -sc 0.95 -p 4 \
    -f <(echo -e "tRNA\nrRNA\nexon\nCDS\nintron") OuroNegro_$1.fa ../ref/$2.fa
  echo "$1 unmapped: $(wc -l < OuroNegro_$1.unmapped.txt)"
done
minimap2 -cx asm5 ../ref/NC_009259.1.fa OuroNegro_cp.fa > cp_vs_ref.paf
minimap2 -cx asm5 ../ref/NC_045135.1.fa OuroNegro_mt.fa > mt_vs_ref.paf
