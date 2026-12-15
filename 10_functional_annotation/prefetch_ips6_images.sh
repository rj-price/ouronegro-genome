#!/bin/bash
#SBATCH -J ips6_img -p medium -c 4 --mem=16G -t 08:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/function/logs/ips6_img_%j.out
# Pre-pull the InterProScan 6.0.3.0 images into the shared cache, under the file names Nextflow expects.
# Needed because Nextflow pulls inside the head job, and mksquashfs for deeptmhmm2 was OOM-killed there (6 GB, 2 Dec 2026).
# Phobius, SignalP 6 and DeepTMHMM 1 are licensed and not run, so their images are not pulled.
set -euo pipefail
CACHE=/mnt/apps/users/jnprice/singularity_cache
export APPTAINER_TMPDIR=${TMPDIR:-/tmp} APPTAINER_CACHEDIR=${TMPDIR:-/tmp}/apptainer_cache
mkdir -p "$APPTAINER_CACHEDIR"
IMAGES=(cath:0.16.10 cdd:1.0 deeptmhmm2:0.1.0-ffccb76 download:1.0 esl-translate:0.46 fingerprintscan:3.597.ebiftp
        groovy:4.0.27-1 hmmer:3.3 idrpred:1.0.3 interpro-n:1.0 ncoils:2.2.1 panther:1.0 pftools:3.2.12 sfld:ebiftp
        smart:1.0 tmbed:1.0.2)
for i in "${IMAGES[@]}"; do
  n=interpro-${i/:/-}.img
  if [ -s "$CACHE/$n" ]; then echo "$n present"; continue; fi
  echo "$(date '+%F %T') pulling $n"
  apptainer pull "$CACHE/$n.tmp" "docker://interpro/$i" && mv "$CACHE/$n.tmp" "$CACHE/$n"
done
echo "$(date '+%F %T') all images present"
