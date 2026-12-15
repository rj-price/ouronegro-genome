#!/bin/bash
#SBATCH -J ips_sum -p short -c 1 --mem=4G -t 01:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/function/logs/ips_sum_%j.out
cd /mnt/shared/scratch/jnprice/private/ouronegro/annotation/function
python3 ips_summary.py results/OuroNegro_v1.tsv ../merge/final_hx/OuroNegro_v1.proteins.fa > ips_summary.tsv
