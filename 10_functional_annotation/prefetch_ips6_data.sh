#!/bin/bash
#SBATCH -J ips6_data -p medium -c 2 --mem=4G -t 24:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/function/logs/ips6_data_%j.out
# Download the InterPro 111.0 data for InterProScan 6.0 into the layout the pipeline's FIND_DATABASES expects
# (<datadir>/<dir>/<version>/), so the run does not download anything itself.
# Written because ftp.ebi.ac.uk refused or timed out connections on 2-3 Dec 2026 and the pipeline's
# DOWNLOAD process has no curl retries. The EBI Globus mirror is tried first, then the FTP site.
# Each archive is resumed until it reaches the server's Content-Length, then MD5-checked; a .done marker is
# written only after it is fully extracted.
set -euo pipefail
DATA=/mnt/apps/users/jnprice/databases/interproscan6
VER=111.0
STAGE=$DATA/_download
MIRRORS=(https://g-a8b222.dd271.03c0.data.globus.org/pub/software/unix/iprscan/6/6.0
         https://ftp.ebi.ac.uk/pub/software/unix/iprscan/6/6.0)
mkdir -p "$STAGE"
get() {  # url out: resume until the file is the size the server reports (curl once exited 0 at 1.1 of 2.7 GB)
  local url=$1 out=$2 len got tries=0
  len=$(curl -fsSI --retry 10 --retry-all-errors --retry-delay 60 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {print $2}' | tail -1)
  if [ -z "$len" ]; then return 1; fi
  while :; do
    got=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ "$got" -eq "$len" ]; then return 0; fi
    if [ "$got" -gt "$len" ]; then rm -f "$out"; fi
    tries=$((tries + 1)); if [ $tries -gt 50 ]; then return 1; fi
    curl -fsS --speed-limit 10240 --speed-time 300 -C - -o "$out" "$url" || sleep 60
  done
}
fetch() {  # archive-dir version
  local a=$1 v=$2 f=$1-$2.tar.gz ok=0
  if [ -e "$STAGE/$a-$v.done" ]; then echo "$a $v present"; return; fi
  for attempt in 1 2; do
    for m in "${MIRRORS[@]}"; do
      echo "$(date '+%F %T') $f from $m (attempt $attempt)"
      curl -fsS --retry 30 --retry-all-errors --retry-delay 60 -o "$STAGE/$f.md5" "$m/$a/$f.md5" || continue
      if get "$m/$a/$f" "$STAGE/$f" && (cd "$STAGE" && md5sum -c "$f.md5"); then ok=1; break 2; fi
      echo "$(date '+%F %T') $f failed from $m"
    done
    rm -f "$STAGE/$f"  # a full-size archive with the wrong MD5: start again from byte 0
  done
  if [ $ok -ne 1 ]; then echo "$f could not be downloaded" >&2; exit 1; fi
  tar -C "$DATA" -zxf "$STAGE/$f"
  rm -f "$STAGE/$f" "$STAGE/$f.md5"
  touch "$STAGE/$a-$v.done"
  echo "$(date '+%F %T') $a $v done"
}
fetch interpro "$VER"
# Versions of the member databases come from InterPro's databases.json (keys normalised as the pipeline does)
python3 - "$DATA/interpro/$VER/databases.json" > "$STAGE/member_versions.tsv" <<'EOF'
import json, re, sys
j = {re.sub(r'[\s\-]+', '', k).lower(): v for k, v in json.load(open(sys.argv[1])).items()}
dirs = {'antifam': 'antifam', 'cathgene3d': 'cath', 'cathfunfam': 'cath', 'cdd': 'cdd', 'hamap': 'hamap',
        'ncbifam': 'ncbifam', 'panther': 'panther', 'pfam': 'pfam', 'pirsf': 'pirsf', 'pirsr': 'pirsr',
        'prints': 'prints', 'prositepatterns': 'prosite', 'prositeprofiles': 'prosite', 'sfld': 'sfld',
        'smart': 'smart', 'superfamily': 'superfamily'}
for d, v in sorted({(d, j[a]) for a, d in dirs.items()}):
    print(d, v, sep='\t')
EOF
cat "$STAGE/member_versions.tsv"
while read -r a v; do fetch "$a" "$v"; done < "$STAGE/member_versions.tsv"
echo "$(date '+%F %T') all data present"
