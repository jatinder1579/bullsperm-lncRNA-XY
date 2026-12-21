#!/usr/bin/env bash
# s4_bam.sh - read pairs in the flagged regions in the 9 ARS-UCD2.0 BAMs: unique, multi-mapping, and with
# alignments on the other sex chromosome.

set -euo pipefail
ST=samtools
B=${PROJECT_DIR:?}/results/04_aligned/ARSUCD2
OUT=${1:?usage}; W="$OUT/work/s4"; mkdir -p "$W"
X=NC_037357.1; Y=NC_082638.1
declare -A COND=([SRR24754567]=Y_sperm [SRR24754568]=Y_sperm [SRR24754569]=Y_sperm [SRR24754570]=X_sperm
  [SRR24754571]=X_sperm [SRR24754572]=X_sperm [SRR24754573]=unsorted [SRR24754574]=unsorted [SRR24754575]=unsorted)
printf "region_id\tname\tsample\tcondition\tpairs\tunique\tmulti\tpct_multi\tmean_NH_multi\tmulti_on_other_sexchr\tmulti_same_chr_elsewhere\ttop_other_sexchr_100kb\n" > "$OUT/s4_bam_evidence.tsv"
for S in SRR24754567 SRR24754568 SRR24754569 SRR24754570 SRR24754571 SRR24754572 SRR24754573 SRR24754574 SRR24754575; do
  BAM="$B/$S.sorted.bam"; [[ -s "$BAM" && -s "$BAM.bai" ]] || { echo "[ERROR] $BAM"; exit 1; }
  echo "[$(date +%T)] $S"
  : > "$W/$S.names"; : > "$W/$S.counts"
  tail -n +2 "$OUT/s4_regions.tsv" | while IFS=$'\t' read -r RID NM CH RS RE OTHER WHY TX; do
    "$ST" view "$BAM" "$CH:$RS-$RE" | awk -F'\t' -v rid="$RID" -v nm="$NM" -v ch="$CH" -v rs="$RS" -v re="$RE" -v oth="$OTHER" \
        -v nf="$W/$S.names" '
      and($2, 4) || and($2, 0x900) || !and($2, 0x40) { next }
      { n++; if ($5 == 60) u++; else { m++; for (i = 12; i <= NF; i++) if ($i ~ /^NH:i:/) nh += substr($i, 6)
          print $1 "\t" rid "\t" ch "\t" rs "\t" re "\t" oth >> nf } }
      END { printf "%s\t%s\t%d\t%d\t%d\t%.1f\n", rid, nm, n, u, m, (m ? nh / m : 0) }' >> "$W/$S.counts"
  done
  cut -f1 "$W/$S.names" | sort -u > "$W/$S.qn"
  "$ST" view -N "$W/$S.qn" "$BAM" "$X" "$Y" | cut -f1,3,4 > "$W/$S.hits"
  awk -F'\t' -v s="$S" -v cond="${COND[$S]}" -v cf="$W/$S.counts" '
    FILENAME == ARGV[1] { reg[$1] = reg[$1] SUBSEP $2; info[$2] = $3 "\t" $4 "\t" $5 "\t" $6; next }
    { if (!($1 in reg)) next
      n = split(reg[$1], rr, SUBSEP)
      for (k = 2; k <= n; k++) { r = rr[k]; split(info[r], a, "\t")
        if ($2 == a[4]) { if (!((r, $1) in oth)) { oth[r, $1]; no[r]++ }; b = $2 ":" int($3 / 100000) * 100000; bin[r, b]++; if (bin[r, b] > bb[r]) { bb[r] = bin[r, b]; bk[r] = b } }
        else if ($2 == a[1] && ($3 < a[2] - 1000 || $3 > a[3])) { if (!((r, $1) in sam)) { sam[r, $1]; ns[r]++ } } } }
    END { while ((getline l < cf) > 0) { split(l, c, "\t"); r = c[1]
            printf "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%.1f\t%s\t%d\t%d\t%s\n", r, c[2], s, cond, c[3], c[4], c[5],
              (c[3] ? 100 * c[5] / c[3] : 0), c[6], no[r] + 0, ns[r] + 0, (r in bk ? bk[r] : "-") } }
  ' <(awk -F'\t' '!seen[$1 FS $2]++' "$W/$S.names") "$W/$S.hits" >> "$OUT/s4_bam_evidence.tsv"
done
echo "[$(date +%T)] s4 done"
