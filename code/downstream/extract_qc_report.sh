#!/usr/bin/env bash
# extract_qc_report.sh - collects the alignment rates (HISAT2 summaries) and the assembly statistics
# (gffcompare) into qc_report/.

set -uo pipefail

OUT="qc_report"
mkdir -p "${OUT}"

SAMPLE_SHEET="${SAMPLE_SHEET:-scripts/sample_sheet.tsv}"
RES="${PROJECT_DIR:?}/results"

BRAHMANY_LOG="/tmp/brahmanY_align_correct.log"
ARSUCD2_LOG="/tmp/ARSUCD2_align_correct.log"

die(){ echo "[ERROR] $*" >&2; exit 1; }

LOGS="${PROJ:-${PROJECT_DIR:?}}/logs"
declare -A RAW_LOG=(
    [brahmanY]="${RAW_LOG_brahmanY:-${LOGS}/03_align_brahmanY.log}"
    [ARSUCD2]="${RAW_LOG_ARSUCD2:-${LOGS}/03_align_ARSUCD2.log}"
)
declare -A CUT_LINE=( [brahmanY]=148 [ARSUCD2]=151 )

verify_no_duplicate_runs () {
    local f="$1"
    local dupes
    dupes=$(grep -oE '\[ALIGN\][^ ]* SRR[0-9]+' "$f" 2>/dev/null | sort | uniq -d | wc -l)
    [[ "${dupes}" -eq 0 ]]
}

regenerate_log () {
    local ref="$1" out="$2"
    local raw="${RAW_LOG[$ref]}" cut="${CUT_LINE[$ref]}"
    if [[ ! -s "${raw}" ]]; then
        echo "[ERROR] ${out} is missing AND the raw log to rebuild it from is also" >&2
        echo "        missing/empty: ${raw}" >&2
        echo "        Set RAW_LOG_${ref}=/path/to/log and re-run, or rebuild manually:" >&2
        echo "          tail -n +${cut} <raw_03_align_${ref}.log> > ${out}" >&2
        return 1
    fi
    echo "[extract] ${out} missing -- regenerating from ${raw} (tail -n +${cut})"
    tail -n +"${cut}" "${raw}" > "${out}.tmp"
    if ! verify_no_duplicate_runs "${out}.tmp"; then
        rm -f "${out}.tmp"
        echo "[ERROR] regenerated ${out} still shows duplicate per-sample [ALIGN] banners" >&2
        echo "        after cutting at line ${cut} -- the documented cut boundary may be" >&2
        echo "        stale, or ${raw} is not the log this boundary was measured against." >&2
        echo "        REFUSING to write a possibly RF-contaminated log. Inspect manually:" >&2
        echo "          grep -n '\\[ALIGN\\]' ${raw} | head -20" >&2
        return 1
    fi
    mv "${out}.tmp" "${out}"
    echo "[extract] ${out} regenerated and verified (no duplicate per-sample runs)"
    return 0
}

for pair in "brahmanY:${BRAHMANY_LOG}" "ARSUCD2:${ARSUCD2_LOG}"; do
    ref="${pair%%:*}"; f="${pair#*:}"
    if [[ -s "${f}" ]]; then
        verify_no_duplicate_runs "${f}" || \
            die "${f} exists but contains duplicate per-sample [ALIGN] banners (RF-contaminated?). Delete it and re-run to regenerate, or fix manually."
    else
        regenerate_log "${ref}" "${f}" || die "could not obtain a verified log for ${ref} (see above)"
    fi
done
[[ -s "${SAMPLE_SHEET}" ]] || die "sample sheet not found: ${SAMPLE_SHEET} (set SAMPLE_SHEET=...)"

declare -A COND REP
while IFS=$'\t' read -r acc cond rep; do
    [[ "$acc" =~ ^# ]] && continue
    [[ -z "$acc" ]] && continue
    COND["$acc"]="$cond"
    REP["$acc"]="$rep"
done < "${SAMPLE_SHEET}"

parse_align_log() {
    local logfile="$1" refname="$2"
    awk -v REF="${refname}" '
        function pct(s,   p) {
            if (match(s, /\(([0-9.]+)%\)/)) {
                p = substr(s, RSTART+1, RLENGTH-2)
                sub(/%\)$/, "", p)
                return p
            }
            return ""
        }
        /\[ALIGN\]/ && match($0, /SRR[0-9]+/) {
            sample = substr($0, RSTART, RLENGTH)
        }
        /Total pairs:/ {
            gsub(/,/, "", $0)
            match($0, /[0-9]+/); total_pairs = substr($0, RSTART, RLENGTH)
        }
        /Aligned concordantly or discordantly 0 time:/ { unaligned_pct = pct($0) }
        /Aligned concordantly 1 time:/                 { uniq_pct     = pct($0) }
        /Aligned concordantly >1 times:/                { multi_pct    = pct($0) }
        /Overall alignment rate:/ {
            match($0, /[0-9.]+%/)
            overall = substr($0, RSTART, RLENGTH-1)
            if (sample != "") {
                printf "%s,%s,%s,%s,%s,%s,%s\n", \
                    REF, sample, total_pairs, uniq_pct, multi_pct, unaligned_pct, overall
            }
            sample = ""
        }
    ' "${logfile}"
}

echo "ref,sample,total_pairs,uniquely_mapped_pct,multi_mapped_pct,unmapped_pct,overall_alignment_rate_pct" \
    > "${OUT}/alignment_stats.csv"
parse_align_log "${BRAHMANY_LOG}" "brahmanY"  >> "${OUT}/alignment_stats.csv"
parse_align_log "${ARSUCD2_LOG}"  "ARSUCD2"   >> "${OUT}/alignment_stats.csv"

N_ROWS=$(($(wc -l < "${OUT}/alignment_stats.csv") - 1))
echo "[extract] alignment_stats.csv: ${N_ROWS} sample rows (want 18 = 9 samples x 2 refs)"

{
    echo "# Alignment statistics (HISAT2, unstranded"
    echo "# RF-run section excluded from both source logs)"
    echo
    echo "| Reference | Sample | Condition | Rep | Total pairs | Uniquely mapped % | Multi-mapped % | Unmapped % | Overall rate % |"
    echo "|---|---|---|---|---|---|---|---|---|"
    tail -n +2 "${OUT}/alignment_stats.csv" | while IFS=, read -r ref sample total uniq multi unmap overall; do
        c="${COND[$sample]:-?}"; r="${REP[$sample]:-?}"
        printf "| %s | %s | %s | %s | %s | %s | %s | %s | %s |\n" \
            "$ref" "$sample" "$c" "$r" "$total" "$uniq" "$multi" "$unmap" "$overall"
    done
    echo
    echo "## Per-reference means"
    echo
    echo "| Reference | Mean overall alignment rate % | Mean uniquely mapped % | Mean multi-mapped % |"
    echo "|---|---|---|---|"
    for REF in brahmanY ARSUCD2; do
        awk -F, -v R="$REF" '
            $1==R { o+=$7; u+=$4; m+=$5; n++ }
            END { if(n>0) printf "| %s | %.2f | %.2f | %.2f |\n", R, o/n, u/n, m/n
                  else printf "| %s | (no rows) | | |\n", R }
        ' "${OUT}/alignment_stats.csv"
    done
} > "${OUT}/alignment_stats.md"

{
    echo "# Assembly completeness and precision (gffcompare)"
    echo
    echo "Reviewer-requested transcript-completeness/precision metrics from"
    echo "gffcompare's own sensitivity/precision report against the reference"
    echo "annotation (no additional tool run - this file was produced by the"
    echo "existing Stage 4b step)."
    echo
    for REF in brahmanY ARSUCD2; do
        for ML in 200 100; do
            SF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.stats"
            echo "## ${REF} - minlen${ML}"
            echo
            if [[ -s "${SF}" ]]; then
                echo '```'
                grep -A11 "Sensitivity" "${SF}" 2>/dev/null
                echo
                grep -E "Missed exons|Novel exons|Missed introns|Novel introns|Missed loci|Novel loci" "${SF}" 2>/dev/null
                echo '```'
            else
                echo "_(stats file not found: ${SF})_"
            fi
            echo
        done
    done
} > "${OUT}/assembly_completeness.md"

{
    echo "# QC Report - Bull X/Y Spermatozoa lncRNA+mRNA Pipeline"
    echo "Generated from existing pipeline outputs; no new analysis was run to"
    echo "produce this report."
    echo
    echo "---"
    echo
    cat "${OUT}/alignment_stats.md"
    echo
    echo "---"
    echo
    cat "${OUT}/assembly_completeness.md"
    echo "---"
    echo
    echo "## PCA / sample-distance plots (already generated by Stage 6)"
    echo
    echo "One plot per reference x arm x length track, from DESeq2's"
    echo "regularized-log PCA on normalized counts. Files:"
    echo
    find "${RES}/07_DE" -name "PCA.pdf" 2>/dev/null | sort | sed 's/^/- /'
    echo
    echo "_(Open each and confirm: samples cluster by condition, no unexpected_"
    echo "_secondary grouping, no single outlier sample far from its replicates._"
    echo "_This is the standard evidence for absence of a batch effect in a_"
    echo "_single-batch design - state explicitly whether library prep/sequencing_"
    echo "_was a single batch.)_"
} > "${OUT}/QC_REPORT.md"

echo
echo "============================================================"
echo " Done. Review before trusting any number:"
echo "   ${OUT}/QC_REPORT.md            (everything, combined)"
echo "   ${OUT}/alignment_stats.csv     (raw, for your own re-tabulation)"
echo "============================================================"
