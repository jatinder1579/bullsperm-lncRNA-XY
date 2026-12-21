#!/usr/bin/env bash
# xy_recount.sh - X- and Y-mapped records per library (samtools idxstats) and uniquely mapped read pairs
# (MAPQ 60, primary, read 1) per 100-kb window on X and Y. Supplementary Table S29.

set -euo pipefail
ST=samtools
B=${PROJECT_DIR:?}/results/04_aligned
OUT=${1:?usage: bash xy_recount.sh OUT_DIR}
[[ -d "$OUT" && -n "$(ls -A "$OUT")" ]] && { echo "[ERROR] $OUT is not empty"; exit 1; }
mkdir -p "$OUT/idxstats"

declare -A XN=([brahmanY]=NC_040105.1 [ARSUCD2]=NC_037357.1)
declare -A YN=([brahmanY]=CM011803.1  [ARSUCD2]=NC_082638.1)
SAMPLES="SRR24754567 SRR24754568 SRR24754569 SRR24754570 SRR24754571 SRR24754572 SRR24754573 SRR24754574 SRR24754575"

printf "ref\tsample\trole\tchrom\tidxstats_mapped\tall_records\tprimary_records\tpairs_primary\tpairs_unique\tpairs_multi\n" > "$OUT/counts.tsv"
printf "ref\tsample\tchrom\twin_start\tall_records\tpairs_unique\n" > "$OUT/y_windows_100kb.tsv"

for REF in brahmanY ARSUCD2; do
  for S in $SAMPLES; do
    BAM="$B/$REF/$S.sorted.bam"
    [[ -s "$BAM" && -s "$BAM.bai" ]] || { echo "[ERROR] missing $BAM or its index"; exit 1; }
    echo "[$(date +%T)] $REF $S"
    "$ST" idxstats "$BAM" > "$OUT/idxstats/${REF}_${S}.tsv"
    for ROLE in X Y; do
      if [[ $ROLE == X ]]; then C=${XN[$REF]}; else C=${YN[$REF]}; fi
      IDX=$(awk -v c="$C" '$1==c{print $3}' "$OUT/idxstats/${REF}_${S}.tsv")
      "$ST" view -@ 2 "$BAM" "$C" | awk -F'\t' -v OFS='\t' -v ref="$REF" -v s="$S" -v role="$ROLE" \
          -v c="$C" -v idx="$IDX" -v wf="$OUT/y_windows_100kb.tsv" '
        $3 != c         { next }                     # mates placed on another sequence
        and($2, 4)      { next }                     # unmapped
        { all++; w = int(($4 - 1) / 100000); if (role == "Y") wa[w]++ }
        and($2, 0x900)  { next }                     # secondary / supplementary
        { prim++ }
        !and($2, 0x40)  { next }                     # count each pair once (read 1)
        { pp++; if ($5 == 60) { pu++; if (role == "Y") wu[w]++ } else pm++ }
        END {
          print ref, s, role, c, idx, all+0, prim+0, pp+0, pu+0, pm+0
          if (role == "Y") for (k in wa) print ref, s, c, k * 100000, wa[k], wu[k]+0 >> wf
        }' >> "$OUT/counts.tsv"
    done
  done
done
echo "[$(date +%T)] done"
