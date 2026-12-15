#!/bin/bash
#SBATCH -J on_org_t2a -p short -c 1 --mem=4G -t 1:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/ncbi_uploads/logs/%x_%j.out
# Build GenBank .sqn files for the chloroplast and mitochondrion (submitted separately from the nuclear WGS).
# Needs template.sbt (https://submit.ncbi.nlm.nih.gov/genbank/template/submission/) in ../05_annotation; TEST=1 skips it.
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/ncbi_uploads/06_organelles
T="-t ../05_annotation/template.sbt"; [ -n "${TEST:-}" ] && T=
for s in cp mt; do
  touch .t2a_start_$s
  conda run --no-capture-output -n table2asn table2asn -i OuroNegro_$s.fsa -f OuroNegro_$s.tbl -o OuroNegro_$s.sqn $T -V vb -Z
  # table2asn leaves an old .val in place when it has nothing to report
  echo "== $s"; if [ OuroNegro_$s.val -nt .t2a_start_$s ]; then grep -o -E '^[A-Za-z]+: valid \[[A-Za-z_.]+\]' OuroNegro_$s.val | sort | uniq -c; else echo "no validator messages"; fi
done
