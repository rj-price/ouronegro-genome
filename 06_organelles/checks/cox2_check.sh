#!/bin/bash
#SBATCH -J on_cox2 -p short -c 1 --mem=2G -t 0:10:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/annot/cox2_check.out
# Is there a cox2 in the mitochondrion? Query: the nuclear COX2 gene OuroNegro_Chr09g024530.1.
cd /mnt/shared/scratch/jnprice/private/ouronegro/organelles/annot
awk '/^>/{p=($1==">OuroNegro_Chr09g024530.1")} p' ../../annotation/merge/final_hx/OuroNegro_v1.proteins.fa > cox2_nuc.faa
grep -v '^>' cox2_nuc.faa | tr -d '\n' | wc -c
for g in OuroNegro_mt.fa ../ref/NC_045135.1.fa OuroNegro_cp.fa; do
  echo "== $g"; conda run --no-capture-output -n blast tblastn -query cox2_nuc.faa -subject $g -evalue 1e-5 -outfmt "6 sseqid pident length qstart qend sstart send evalue bitscore" | head -5
done
