#!/bin/bash
#SBATCH -J on_nlrann -p short -c 16 --mem=32G -t 6:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/logs/%x_%j.out
# NLR-Annotator v2.1b on OuroNegro v1 (genome-level NLR loci; no gene models needed).
set -euo pipefail
BASE=/mnt/shared/scratch/jnprice/private/ouronegro/annotation
N=/mnt/apps/users/jnprice/conda/envs/nlrtracker/share/NLR-Annotator
cd $BASE/nlr_annotator
conda run --no-capture-output -n nlrtracker java -Xmx28g -jar $N/NLR-Annotator-v2.1b.jar -i $BASE/genome/OuroNegro_v1.fa \
    -x $N/src/mot.txt -y $N/src/store.txt -t $SLURM_CPUS_PER_TASK \
    -o OuroNegro_v1_NLR.txt -g OuroNegro_v1_NLR.gff -b OuroNegro_v1_NLR.bed -m OuroNegro_v1_NLR_motifs.bed -a OuroNegro_v1_NBARC.aln
