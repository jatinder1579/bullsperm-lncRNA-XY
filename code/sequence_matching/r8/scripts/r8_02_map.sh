#!/usr/bin/env bash
# r8_02_map.sh - step 2: query sequences and minimap2 alignment to the other reference (settings as 02_extract_map.sh).

set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); BASE=$(dirname "$HERE"); WORK=$BASE/work
GEN=${PROJECT_DIR:?}/reference_local
source "$(conda info --base)/etc/profile.d/conda.sh"

set +eu; conda activate TRANSCRIPT; set -eu
command -v gffread >/dev/null || { echo "ERROR: gffread not found"; exit 1; }
for ref in brahmanY ARSUCD2; do
    gffread -w "$WORK/query_${ref}.fa" -g "$GEN/$ref/genome.fa" "$WORK/query_${ref}.gtf"
    echo "$(date '+%F %T') $ref: $(grep -c '>' "$WORK/query_${ref}.fa") query sequences"
done
set +eu; conda deactivate; conda activate XREF; set -eu
command -v minimap2 >/dev/null || { echo "ERROR: minimap2 not found"; exit 1; }
echo "minimap2 $(minimap2 --version)"
for pair in "brahmanY ARSUCD2" "ARSUCD2 brahmanY"; do
    set -- $pair; q=$1; t=$2
    echo "$(date '+%F %T') mapping $q queries -> $t genome"
    # -x splice:hq spliced alignment of high-quality transcripts; -c CIGAR in the PAF output
    minimap2 -x splice:hq -c -t 12 "$GEN/$t/genome.fa" "$WORK/query_${q}.fa" > "$WORK/${q}_to_${t}.paf.tmp"
    rc=$?
    mv "$WORK/${q}_to_${t}.paf.tmp" "$WORK/${q}_to_${t}.paf"
    echo "$(date '+%F %T') rc=$rc; lines $(wc -l < "$WORK/${q}_to_${t}.paf"); queries with an alignment $(cut -f1 "$WORK/${q}_to_${t}.paf" | sort -u | wc -l)"
done
echo "$(date '+%F %T') done"
