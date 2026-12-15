#!/bin/bash
# Place the Valentini et al. (2017) markers flanking Co-3^4/Phg-3 (KASP152-KASP153) and Ur-14
# (BARCPVSSR04596-BARCPVSSR04599), plus six other markers from their Pv04 map, on Ouro Negro v1 and
# G19833 v2.0 by BLASTn of the published primers (Tables 3 and 4 of the paper; KASP primers without the
# FAM/HEX tails, allele-1 form). Output: valentini_markers.tsv, one row per primer hit on Chr04 that covers
# >= primer length - 3 with <= 2 mismatches. (8 Dec 2026)
set -euo pipefail
B=/mnt/apps/users/jnprice/conda/envs/blast/bin
S=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin/samtools
ON=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/genome/OuroNegro_v1.fa
G=/mnt/shared/scratch/awebb/HB_reads/G19833_contiguous/Pvulgaris_442_v2.0.softmasked.fa
D=$(cd "$(dirname "$0")" && pwd)
T=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$T"' EXIT
$S faidx $ON Chr04 | sed 's/^>Chr04/>OuroNegro_v1/' > $T/db.fa
$S faidx $G Chr04 | tr a-z A-Z | sed 's/^>CHR04/>G19833_v2.0/' >> $T/db.fa
$B/makeblastdb -in $T/db.fa -dbtype nucl -out $T/db > /dev/null
$B/blastn -task blastn-short -word_size 7 -evalue 1 -max_target_seqs 5 -max_hsps 20 \
  -query $D/valentini_primers.fa -db $T/db \
  -outfmt "6 qseqid sseqid pident length qlen mismatch sstart send evalue" |
  awk -v OFS='\t' 'BEGIN{print "primer","assembly","start","end","aligned","primer_len","mismatches"}
                   $4 >= $5 - 3 && $6 <= 2 {print $1,$2,$7,$8,$4,$5,$6}' |
  sort -k2,2 -k3,3n > $D/valentini_markers.tsv
column -t $D/valentini_markers.tsv
