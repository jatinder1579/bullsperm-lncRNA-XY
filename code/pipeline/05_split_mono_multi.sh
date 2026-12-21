#!/usr/bin/env bash
# 05_split_mono_multi.sh - mono-exonic arm: FEELnc_filter with --monoex 1 into a separate folder, then the output
# is split by exon count. The multi-exonic part must match the main run, otherwise the script stops.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/00_config.sh"

REF_NAME="${REF_NAME:?set REF_NAME=brahmanY or ARSUCD2}"
MINLENS="${MINLENS:-100 200}"

SPLIT_ROOT="${OUT_ROOT}/06_feelnc_split/${REF_NAME}"
mkdir -p "${SPLIT_ROOT}"

log () { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die () { echo "[ERROR] $*" >&2; exit 1; }

exon_count_split () {
    local in_gtf="$1" mono_out="$2" multi_out="$3"
    awk -F'\t' -v MONO="${mono_out}" -v MULTI="${multi_out}" '
        function tid(s,   t) {
            if (match(s, /transcript_id "[^"]+"/))
                return substr(s, RSTART+15, RLENGTH-16)
            return ""
        }
        NR==FNR {
            if ($0 ~ /^#/) next
            if ($3 == "exon") { t = tid($9); if (t != "") n[t]++ }
            next
        }
        {
            if ($0 ~ /^#/) next
            t = tid($9); if (t == "") next
            if (n[t] == 1) print > MONO
            else if (n[t] > 1) print > MULTI
        }
    ' "${in_gtf}" "${in_gtf}"
}

count_tx () {
    awk -F'\t' '$3=="exon" && match($9,/transcript_id "[^"]+"/){
        print substr($9,RSTART+15,RLENGTH-16)}' "$1" 2>/dev/null | sort -u | wc -l
}

echo "============================================================"
echo " Split mono/multi | ref=${REF_NAME}"
echo " Isolated filter root : ${SPLIT_ROOT}"
echo " Established results  : ${FEELNC_OUT}   (read-only here)"
echo "============================================================"

for ML in ${MINLENS}; do
    echo
    echo "------------------------------------------------------------"
    echo " minlen${ML}"
    echo "------------------------------------------------------------"

    ESTABLISHED="${FEELNC_OUT}/minlen${ML}/candidates.filtered.gtf"
    [[ -s "${ESTABLISHED}" ]] \
        || die "established filtered GTF missing: ${ESTABLISHED}"

    OUT_ML="${SPLIT_ROOT}/minlen${ML}"
    ALL_GTF="${OUT_ML}/candidates.filtered.gtf"
    MONO_GTF="${OUT_ML}/candidates.mono.gtf"
    MULTI_GTF="${OUT_ML}/candidates.multi.gtf"
    mkdir -p "${OUT_ML}"

    if [[ -s "${ALL_GTF}" && "${ALL_GTF}" -nt "${ESTABLISHED}" ]]; then
        log "[SKIP] mono-inclusive filter already present: ${ALL_GTF}"
    else
        log "[FILTER] FEELnc_filter --monoex 1 (isolated) ..."
        FEELNC_OUT="${SPLIT_ROOT}" \
        FEELNC_MONOEX=1 \
        REF_NAME="${REF_NAME}" MINLEN="${ML}" MODE=filter \
            python3 "${HERE}/05_feelnc.py" \
            || die "FEELnc_filter (monoex=1) failed for minlen${ML}"
    fi
    [[ -s "${ALL_GTF}" ]] || die "expected filter output missing: ${ALL_GTF}"

    N_ALL=$(count_tx "${ALL_GTF}")
    log "[FILTER] mono-inclusive candidates: ${N_ALL}"

    : > "${MONO_GTF}"; : > "${MULTI_GTF}"
    log "[SPLIT] partitioning by exon count ..."
    exon_count_split "${ALL_GTF}" "${MONO_GTF}" "${MULTI_GTF}"

    N_MONO=$(count_tx "${MONO_GTF}")
    N_MULTI=$(count_tx "${MULTI_GTF}")
    log "[SPLIT] monoexonic : ${N_MONO}"
    log "[SPLIT] multiexonic: ${N_MULTI}"

    [[ "${N_MONO}" -gt 0 ]] \
        || die "monoexonic set is EMPTY - did patch_monoex_env.py run? Is FEELNC_MONOEX honored?"

    N_EST_MULTI=$(awk -F'\t' '$3=="exon" && match($9,/transcript_id "[^"]+"/){
        print substr($9,RSTART+15,RLENGTH-16)}' "${ESTABLISHED}" \
        | sort | uniq -c | awk '$1>1{n++} END{print n+0}')

    log "[CHECK] multiexonic here=${N_MULTI}  established=${N_EST_MULTI}"
    if [[ "${N_MULTI}" -ne "${N_EST_MULTI}" ]]; then
        die "MULTIEXONIC MISMATCH (${N_MULTI} vs ${N_EST_MULTI}).
        --monoex should not affect multi-exonic transcripts. Something else
        differs between this run and the one that produced your finished
        results. STOPPING so nothing downstream is built on a shifted set.
        Investigate before continuing."
    fi
    log "[CHECK] OK - multi-exonic set reproduced exactly."

    echo
    echo "  MONO arm GTF : ${MONO_GTF}   (${N_MONO} transcripts)"
    echo "  (multi arm already analyzed: ${ESTABLISHED})"
done

echo
echo "============================================================"
echo " SPLIT COMPLETE"
echo " Next: run the cascade on the mono arm:"
echo "   REF_NAME=${REF_NAME} bash scripts/05k_cascade_mono.sh"
echo "============================================================"
