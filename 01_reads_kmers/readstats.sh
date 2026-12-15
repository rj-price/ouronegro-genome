#!/bin/bash
#SBATCH -p short -c 4 --mem=4G -t 4:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/logs/%x_%j.out
# usage: sbatch -J stats_<set> readstats.sh <fastq> <outdir> [n_records]
# n_records: use only the first N records (for a truncated FASTQ)
set -euo pipefail
FQ=$1; OUT=$2; NREC=${3:-}
SEQKIT=/mnt/apps/users/jnprice/conda/envs/illumina_assembly/bin/seqkit
reads() { if [ -n "$NREC" ]; then head -n $((NREC*4)) "$FQ"; else cat "$FQ"; fi; }
reads | $SEQKIT stats -a -T -j $SLURM_CPUS_PER_TASK - > $OUT/seqkit_stats.tsv
reads | $SEQKIT fx2tab -n -i -l -q -j $SLURM_CPUS_PER_TASK - | gzip > $OUT/read_len_qual.tsv.gz
