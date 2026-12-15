#!/usr/bin/env bash
#SBATCH -J ips6_head
#SBATCH --partition=long
#SBATCH --mem=6G
#SBATCH --cpus-per-task=2
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/ips6_head_%j.out
# Functional annotation of the release gene set (annotation/merge/final_hx, 26,065 proteins)
# with InterProScan 6 (EBI's Nextflow pipeline), all locally (no Matches API), with GO terms and pathways.
# Analyses: every free one, i.e. the 18 defaults plus DeepTMHMM2 and TMbed on GPU.
# Not run: Phobius, SignalP 6 and DeepTMHMM 1, which need separately licensed software.
# Data (InterPro 111.0 and member databases) and images are fetched first by prefetch_ips6_data.sh and
# prefetch_ips6_images.sh (ftp.ebi.ac.uk was unreliable and the deeptmhmm2 pull was OOM-killed in this job, 2 Dec 2026).
# --globus: any remaining download uses EBI's Globus mirror, which answered when the FTP site did not.
# --skip-interpro-version-check: the built-in check timed out against the EBI FTP (2 Dec 2026). InterPro 111.0 is
# listed as compatible with 6.0 in https://ftp.ebi.ac.uk/pub/databases/interpro/iprscan/6/6.0/versions.json (checked by hand).
# Run from annotation/function/:  sbatch --dependency=afterok:<img>:<data> run_ips6.sh -resume
set -euo pipefail
export NXF_OPTS='-Xms1g -Xmx4g'
DATA=/mnt/apps/users/jnprice/databases/interproscan6
APPS=antifam,cathgene3d,cathfunfam,cdd,coils,hamap,mobidblite,ncbifam,panther,pfam,pirsf,pirsr,prints,prositepatterns,prositeprofiles,sfld,smart,superfamily,deeptmhmm2,tmbed
mkdir -p "$DATA"

conda run --no-capture-output -n nextflow nextflow run ebi-pf-team/interproscan6 -r 6.0.3.0 \
    -profile singularity -c ips6.config \
    --input /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge/final_hx/OuroNegro_v1.proteins.fa \
    --datadir "$DATA" --interpro 111.0 --skip-interpro-version-check --globus --no-matches-api \
    --applications "$APPS" --use-gpu \
    --goterms --pathways --cpus 8 \
    --outdir results --outprefix OuroNegro_v1 \
    "$@"
