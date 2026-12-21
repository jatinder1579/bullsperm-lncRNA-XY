#!/usr/bin/env bash
# run_all.sh - check of the sex-linked gene classification on ARS-UCD2.0: genes on X and Y, the
# pseudoautosomal region, X/Y copies (BLAST) and mapping in the BAMs; effect on the sex-linkage tests.
# Usage: bash run_all.sh OUT_DIR (OUT_DIR must be new or empty)

set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:?usage: bash run_all.sh OUT_DIR [FROM_STEP]}; FROM=${2:-1}
if [[ $FROM == 1 ]]; then [[ -d "$OUT" && -n "$(ls -A "$OUT")" ]] && { echo "[ERROR] $OUT is not empty"; exit 1; }
else [[ -s "$OUT/s1_tested_all.tsv" ]] || { echo "[ERROR] no step-1 outputs in $OUT"; exit 1; }; fi
mkdir -p "$OUT/work"; OUT=$(cd "$OUT" && pwd); W="$OUT/work"
s() { [[ $FROM -le $1 ]]; }
if [[ $FROM -gt 1 ]]; then
  (( FROM <= 2 )) && rm -f "$OUT"/s2_* "$W"/block_*.fa
  (( FROM <= 3 )) && rm -f "$OUT"/s3_*.blast.tsv "$OUT/s3_copies.tsv" "$OUT/s3_queries.fa" "$OUT/s4_regions.tsv"
  (( FROM <= 4 )) && rm -rf "$OUT"/s4_bam_evidence.tsv "$W/s4"
  rm -f "$OUT"/s5_*
fi
E="${CONDA_PREFIX:?}/bin"
GENOME=${PROJECT_DIR:?}/reference_local/ARSUCD2/genome.fa
X=NC_037357.1; Y=NC_082638.1; T=4
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen"
t() { echo "[$(date +%T)] $*"; }

if s 1; then t "step 1: scope"; "$E/Rscript" "$HERE/s1_scope.R" "$OUT"; fi

if [[ ! -s "$W/db_Y.nsq" ]]; then
  t "X / Y sequences and BLAST databases"
  "$E/samtools" faidx "$GENOME" "$X" > "$W/X.fa"
  "$E/samtools" faidx "$GENOME" "$Y" > "$W/Y.fa"
  "$E/makeblastdb" -in "$W/X.fa" -dbtype nucl -out "$W/db_X" > /dev/null
  "$E/makeblastdb" -in "$W/Y.fa" -dbtype nucl -out "$W/db_Y" > /dev/null
fi

if s 2; then t "step 2: PAR"; "$E/python3" -u "$HERE/s2_par.py" "$OUT" "$W" "$E/blastn" "$T"; fi

if s 3; then
t "step 3: transcripts vs the other sex chromosome"
"$E/gffread" -w "$W/q_tested.fa" -g "$GENOME" "$OUT/s3_query_tested.gtf"
"$E/gffread" -w "$W/q_reference.fa" -g "$GENOME" "$OUT/s3_query_reference.gtf"
cat "$W/q_tested.fa" "$W/q_reference.fa" > "$OUT/s3_queries.fa"
awk '/^>/{split(substr($1,2),a,"__"); keep = (a[2]=="X")} keep' "$OUT/s3_queries.fa" > "$W/q_X.fa"
awk '/^>/{split(substr($1,2),a,"__"); keep = (a[2]=="Y")} keep' "$OUT/s3_queries.fa" > "$W/q_Y.fa"
echo "  queries: $(grep -c '>' "$OUT/s3_queries.fa") (X-linked $(grep -c '>' "$W/q_X.fa"), Y-linked $(grep -c '>' "$W/q_Y.fa"))"
"$E/blastn" -task megablast -query "$W/q_X.fa" -db "$W/db_Y" -evalue 1e-10 -max_hsps 500 -num_threads $T -mt_mode 1 -outfmt "$FMT" -out "$OUT/s3_X_vs_Y.blast.tsv"
"$E/blastn" -task megablast -query "$W/q_Y.fa" -db "$W/db_X" -evalue 1e-10 -max_hsps 500 -num_threads $T -mt_mode 1 -outfmt "$FMT" -out "$OUT/s3_Y_vs_X.blast.tsv"
"$E/python3" "$HERE/s3_copies.py" "$OUT"
fi

if s 4; then t "step 4: BAM evidence"; bash "$HERE/s4_bam.sh" "$OUT"; fi

t "step 5: impact"
"$E/Rscript" "$HERE/s5_impact.R" "$OUT"
t "done"
