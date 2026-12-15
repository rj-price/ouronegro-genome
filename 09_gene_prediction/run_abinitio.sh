#!/bin/bash
#SBATCH -p gpu --gres=gpu:a100:1 -c 16 --mem=128G -t 24:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/logs/%x_%j.out
# Deep-learning ab initio gene prediction on unmasked OuroNegro v1, plant models (setup as ~/projects/niab/jnprice/ab_initio_test).
# usage: sbatch -J <tool>_ON run_abinitio.sh <helixer|tiberius|annevo|oriongeno>
set -euo pipefail
TOOL=$1
APPS=/mnt/apps/users/jnprice
BASE=/mnt/shared/scratch/jnprice/private/ouronegro/annotation
GENOME=$BASE/genome/OuroNegro_v1.fa
OUT=$BASE/abinitio/$TOOL; mkdir -p $OUT && cd $OUT
echo "$(date) $TOOL on $(hostname)"; nvidia-smi -L
case $TOOL in
  helixer)
    apptainer exec --nv -B /mnt $APPS/singularity_cache/helixer.sif \
      Helixer.py --fasta-path $GENOME --lineage land_plant --species Phaseolus_vulgaris_OuroNegro \
      --gff-output-path OuroNegro_helixer.gff3 --temporary-dir $TMPDIR ;;
  tiberius)
    apptainer exec --nv -B /mnt $APPS/Tiberius/singularity/tiberius_2.0.7.sif \
      python $APPS/Tiberius/tiberius.py --genome $GENOME --model_cfg angiosperms \
      --out OuroNegro_tiberius.gtf OuroNegro_tiberius.gff3 \
      --codingseq OuroNegro_tiberius_cds.fasta --protseq OuroNegro_tiberius_prot.fasta ;;
  annevo)
    cd $APPS/ANNEVO
    conda run --no-capture-output -n annevo python annotation.py -g $GENOME \
      -m saved_model/ANNEVO_Magnoliopsida.pt -l Magnoliopsida -o $OUT/OuroNegro_annevo.gff3 \
      --batch_size 32 -t $SLURM_CPUS_PER_TASK --show_log ;;
  oriongeno)
    cd $APPS/OrionGeno
    export HF_HOME=$APPS/OrionGeno/.cache/oriongeno/huggingface TORCH_EXTENSIONS_DIR=$APPS/OrionGeno/.cache/oriongeno/torch_extensions
    conda run --no-capture-output -n oriongeno python main.py --genome $GENOME \
      --output $OUT/OuroNegro_oriongeno.gtf --checkpoint weights/checkpoints/oriongeno_plants \
      --species-name Phaseolus_vulgaris ;;
  *) echo "Unknown tool $TOOL"; exit 1 ;;
esac
echo "$(date) done"
