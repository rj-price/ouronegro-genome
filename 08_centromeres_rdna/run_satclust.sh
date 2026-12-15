#!/bin/bash
#SBATCH -J on_satclust -p short -c 16 --mem=32G -t 4:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/centromeres/logs/%x_%j.out
# All-vs-all BLAST of TRF array consensuses (>=5 kb arrays, period >=90) and clustering into satellite families.
set -euo pipefail
D=/home/jnprice/scratch/private/ouronegro/annotation/centromeres/trf
B=/mnt/apps/users/jnprice/conda/envs/blast/bin
cd $D
$B/blastn -query cons.fa -db cons2 -outfmt "6 qseqid sseqid pident length qlen" -evalue 1e-10 -num_threads 16 -max_target_seqs 5000 > allv.tsv
conda run --no-capture-output -n data_science python ../cluster_sats.py allv.tsv sat_families.tsv
