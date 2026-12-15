#!/bin/bash
#SBATCH -J on_earlgrey -p himem -c 32 --mem=256G -t 14-00:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/logs/%x_%j.out
# EarlGrey de novo TE annotation of OuroNegro v1; soft-masked genome for gene prediction (-d yes), Helitrons via HELIANO.
set -euo pipefail
BASE=/mnt/shared/scratch/jnprice/private/ouronegro/annotation
OUT=${OUT:-$BASE/earlgrey_v2}
mkdir -p $OUT
conda run --no-capture-output -n earlgrey earlGrey -g $BASE/genome/OuroNegro_v1.fa -s OuroNegro -o $OUT \
    -t $SLURM_CPUS_PER_TASK -r viridiplantae -c yes -m yes -d yes -e yes
