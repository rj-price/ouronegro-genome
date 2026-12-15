#!/bin/bash
#SBATCH -J on_busco_prot
#SBATCH -p short
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -o logs/%x_%j.out
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/annotation
E=/mnt/apps/users/jnprice/conda/envs
G=genome/OuroNegro_v1.fa
DB=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/busco_db
BUSCO="apptainer exec -B /mnt/shared /mnt/apps/users/jnprice/apptainer_cache/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-96-963bad66c10646cf0adb1967cc462ad04d02789ddbfae4fbb94182291dbddf8c-data.img busco"
for t in helixer tiberius annevo oriongeno; do
  f=abinitio/$t/OuroNegro_$t.gff3; [ -f $f ] || f=abinitio/$t/OuroNegro_$t.gtf
  $E/evm/bin/gffread $f -g $G -y busco_prot/$t.prot.raw.fa
  # longest isoform not needed (one tx per gene); drop stop-codon dots
  sed '/^>/!s/\.//g' busco_prot/$t.prot.raw.fa > busco_prot/$t.prot.fa
  $BUSCO -i busco_prot/$t.prot.fa -m proteins -l fabales_odb12 \
    --download_path $DB --offline -c 32 -o $t --out_path busco_prot -f --opt-out-run-stats
done
grep -H "C:" busco_prot/*/short_summary*.txt
