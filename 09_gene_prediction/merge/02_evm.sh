#!/bin/bash
#SBATCH -J on_evm -p medium -c 32 --mem=64G -t 24:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge/logs/%x_%j.out
# EVM 2.1.0 consensus of BRAKER3, Helixer, Tiberius, ANNEVO and OrionGeno; weights in weights${RUN:+_$RUN}.txt (default: BRAKER3 3, others 1). No protein or transcript tracks.
set -euo pipefail
# RUN names the weight set: weights${RUN:+_$RUN}.txt -> evm${RUN:+_$RUN}/
R=${RUN:+_$RUN}
M=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge
G=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/genome/OuroNegro_v1.fa
mkdir -p $M/evm$R && cd $M/evm$R
conda run --no-capture-output -n evm EVidenceModeler --sample_id OuroNegro --genome $G \
  --weights $M/weights$R.txt --gene_predictions $M/gene_predictions.gff3 \
  --segmentSize 1000000 --overlapSize 100000 --CPU $SLURM_CPUS_PER_TASK --exec_dir $M/evm$R
ls -la OuroNegro.EVM.gff3
echo "EVM genes: $(awk '$3=="gene"' OuroNegro.EVM.gff3 | wc -l)"
