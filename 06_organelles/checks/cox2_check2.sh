#!/bin/bash
#SBATCH -J on_cox2b -p short -c 1 --mem=2G -t 0:10:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/annot/cox2_check2.out
cd /mnt/shared/scratch/jnprice/private/ouronegro/organelles/annot
python3 cox2_region.py
echo "== all tblastn HSPs, evalue 10, mt 140-165 kb"
conda run --no-capture-output -n blast tblastn -query cox2_nuc.faa -subject OuroNegro_mt.fa -evalue 10 -outfmt "6 pident length qstart qend sstart send evalue" | awk '$5>140000 && $5<165000'
echo "== annotated features near 150 kb"
awk -F'\t' '$4<160000 && $5>140000 && $3=="gene"' OuroNegro_mt.gff3 | cut -f3-5,7,9 | cut -c1-120
awk -F'\t' '$4<160000 && $5>140000 && $3=="gene"' ../ref/NC_045135.1.gff3 | cut -f3-5,7,9 | cut -c1-160
