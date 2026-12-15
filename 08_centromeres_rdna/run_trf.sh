#!/bin/bash
#SBATCH -J on_trf -p medium -c 16 --mem=32G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/centromeres/logs/%x_%j.out
# Tandem Repeats Finder on each v1 sequence (periods up to 2 kb) to find centromeric satellite arrays.
set -euo pipefail
T=/home/jnprice/scratch/private/ouronegro
O=$T/annotation/centromeres/trf
E=/mnt/apps/users/jnprice/conda/envs/earlgrey/bin
cd $TMPDIR
awk '/^>/{f=substr($1,2)".fa"} {print > f}' $T/annotation/genome/OuroNegro_v1.fa
ls *.fa | xargs -P 16 -I{} sh -c "$E/trf {} 2 7 7 80 10 50 2000 -d -h -ngs > {}.dat"
cat *.fa.dat > $O/OuroNegro_v1.trf.dat
