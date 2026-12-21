#!/usr/bin/env bash
# 05k_cascade_mono.sh - coding-potential consensus for the mono-exonic arm, as a cascade: CPAT, then CPC2, CNCI and
# Pfam, each scoring only the transcripts still called non-coding. Output goes to a separate folder.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/00_config.sh"

REF_NAME="${REF_NAME:?set REF_NAME=brahmanY or ARSUCD2}"
MINLENS="${MINLENS:-200 100}"

SPLIT_ROOT="${OUT_ROOT}/06_feelnc_split/${REF_NAME}"
MONO_ROOT="${OUT_ROOT}/06_codpot_mono/${REF_NAME}"
MONO_FEELNC_OUT="${OUT_ROOT}/mono_arm/${REF_NAME}/06_feelnc"
mkdir -p "${MONO_ROOT}"

log () { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die () { echo "[ERROR] $*" >&2; exit 1; }

count_ids () { wc -l < "$1" 2>/dev/null | tr -d ' ' || echo 0; }
count_tx () {
    awk -F'\t' '$3=="exon" && match($9,/transcript_id "[^"]+"/){
        print substr($9,RSTART+15,RLENGTH-16)}' "$1" 2>/dev/null | sort -u | wc -l
}
subset_gtf () {
    awk -F'\t' -v IDS="$2" '
        BEGIN { while ((getline l < IDS) > 0) { gsub(/[ \t\r]/, "", l); if (l!="") keep[l]=1 } }
        /^#/ { next }
        { if (match($9, /transcript_id "[^"]+"/)) {
              t = substr($9, RSTART+15, RLENGTH-16)
              if (t in keep) print
          } }
    ' "$1" > "$3"
}

STEPS=(
    "cpat:05_cpat.sh:predict:cpat"
    "cpc2:05g_cpc2.sh::cpc2"
    "cnci:05f_cnci.sh::cnci"
    "pfam:05h_pfam.sh::pfam"
)

REAL_FEELNC_OUT="${OUT_ROOT}/06_feelnc/${REF_NAME}"
[[ "${MONO_FEELNC_OUT}" != "${REAL_FEELNC_OUT}" ]] \
    || die "MONO_FEELNC_OUT resolved to the REAL FEELNC_OUT - refusing to run.
    This is exactly the v2 bug. Fix the path constant before proceeding."

log "[PREFLIGHT] verifying each step honors CODPOT_INPUT_GTF ..."
for entry in "${STEPS[@]}"; do
    IFS=':' read -r TOOL SCRIPT ARGS IDBASE <<< "${entry}"
    S="${HERE}/${SCRIPT}"
    [[ -f "${S}" ]] || die "step script missing: ${S}"
    grep -q '05_codpot_common' "${S}" \
        || die "${SCRIPT} does not source 05_codpot_common.sh - would IGNORE
        CODPOT_INPUT_GTF. Refusing to run."
    grep -q 'cp_candidates_fa' "${S}" \
        || die "${SCRIPT} never calls cp_candidates_fa - would IGNORE
        CODPOT_INPUT_GTF. Refusing to run."
    echo "    OK  ${SCRIPT} ${ARGS}"
done
log "[PREFLIGHT] all per-tool steps honor the input override."
log "[PREFLIGHT] consensus compat root (isolated): ${MONO_FEELNC_OUT}"
log "[PREFLIGHT] real multi-exonic root (untouched): ${REAL_FEELNC_OUT}"

echo "============================================================"
echo " MONOEXONIC cascade (v3) | ref=${REF_NAME}"
echo " arm root      : ${MONO_ROOT}"
echo " compat root   : ${MONO_FEELNC_OUT}  (separate from FEELNC_OUT)"
echo "============================================================"

for ML in ${MINLENS}; do
    echo
    echo "############################################################"
    echo "# minlen${ML}"
    echo "############################################################"

    MONO_GTF="${SPLIT_ROOT}/minlen${ML}/candidates.mono.gtf"
    [[ -s "${MONO_GTF}" ]] \
        || die "monoexonic GTF missing: ${MONO_GTF}
        Run first:  REF_NAME=${REF_NAME} bash scripts/05_split_mono_multi.sh"

    REAL_RF="${REAL_FEELNC_OUT}/minlen${ML}/comparison/ids_intersection.txt"
    REAL_BASELINE=""
    [[ -s "${REAL_RF}" ]] && REAL_BASELINE=$(count_ids "${REAL_RF}")

    WORK="${MONO_ROOT}/minlen${ML}"
    FINAL="${WORK}/final"
    mkdir -p "${WORK}" "${FINAL}"

    CUR_GTF="${MONO_GTF}"
    N0=$(count_tx "${CUR_GTF}")
    log "[START] monoexonic candidates: ${N0}"

    for entry in "${STEPS[@]}"; do
        IFS=':' read -r TOOL SCRIPT ARGS IDBASE <<< "${entry}"
        STEP_DIR="${WORK}/step_${TOOL}"
        IDS="${STEP_DIR}/minlen${ML}/${IDBASE}/${IDBASE}_noncoding_ids.txt"

        echo
        echo "------------------------------------------------------------"
        log "[${TOOL^^}] input: ${CUR_GTF} ($(count_tx "${CUR_GTF}") tx)"

        if [[ -s "${IDS}" && "${IDS}" -nt "${CUR_GTF}" ]]; then
            log "[${TOOL^^}] [SKIP] up to date"
        else
            mkdir -p "${STEP_DIR}"
            log "[${TOOL^^}] running ${SCRIPT} ${ARGS} (isolated CODPOT_DIR) ..."
            REF_NAME="${REF_NAME}" \
            MINLENS="${ML}" \
            CODPOT_INPUT_GTF="${CUR_GTF}" \
            CODPOT_DIR="${STEP_DIR}" \
                bash "${HERE}/${SCRIPT}" ${ARGS} \
                || die "${TOOL} failed on the monoexonic arm (minlen${ML})"
        fi

        [[ -s "${IDS}" ]] || die "${TOOL} produced no non-coding IDs at: ${IDS}"
        N=$(count_ids "${IDS}")
        log "[${TOOL^^}] non-coding: ${N}"
        [[ "${N}" -gt 0 ]] || die "${TOOL} returned an EMPTY non-coding set."

        mkdir -p "${FINAL}/minlen${ML}/${IDBASE}"
        cp "${IDS}" "${FINAL}/minlen${ML}/${IDBASE}/${IDBASE}_noncoding_ids.txt"

        NEXT_GTF="${WORK}/survivors_after_${TOOL}.gtf"
        subset_gtf "${CUR_GTF}" "${IDS}" "${NEXT_GTF}"
        NS=$(count_tx "${NEXT_GTF}")
        log "[${TOOL^^}] survivors carried forward: ${NS}"
        [[ "${NS}" -gt 0 ]] || die "no survivors after ${TOOL} - stopping."
        CUR_GTF="${NEXT_GTF}"
    done

    echo
    log "[CONSENSUS] running 05i on the monoexonic arm (isolated FEELNC_OUT) ..."
    REF_NAME="${REF_NAME}" \
    MINLENS="${ML}" \
    CODPOT_INPUT_GTF="${MONO_GTF}" \
    CODPOT_DIR="${FINAL}" \
    FEELNC_OUT="${MONO_FEELNC_OUT}" \
        bash "${HERE}/05i_codpot_consensus.sh" \
        || die "consensus failed on the monoexonic arm (minlen${ML})"

    CONS="${FINAL}/minlen${ML}/consensus/lncRNA_consensus_ids.txt"
    [[ -s "${CONS}" ]] || die "consensus produced no IDs: ${CONS}"
    NC=$(count_ids "${CONS}")

    LAST="${FINAL}/minlen${ML}/pfam/pfam_noncoding_ids.txt"
    NL=$(count_ids "${LAST}")
    log "[VERIFY] consensus=${NC}  last-cascade-step=${NL}"
    [[ "${NC}" -eq "${NL}" ]] && log "[VERIFY] OK - cascade and consensus agree." \
        || echo "[WARN] consensus (${NC}) != final cascade step (${NL}) - inspect."

    if [[ -n "${REAL_BASELINE}" ]]; then
        n=$(count_ids "${REAL_RF}")
        if [[ "${n}" -eq "${REAL_BASELINE}" ]]; then
            log "[GUARD] real multi-exonic ids_intersection.txt intact (${n})"
        else
            echo "[ERROR] real multi-exonic ids_intersection.txt CHANGED: ${REAL_BASELINE} -> ${n}"
            echo "        Something wrote to the REAL path during this run. STOP and investigate:"
            echo "        ${REAL_RF}"
        fi
    fi

    echo
    echo "  MONO consensus lncRNAs (minlen${ML}): ${NC}"
    echo "  -> ${CONS}"
    echo "  (compat copy isolated at: ${MONO_FEELNC_OUT}/minlen${ML}/comparison/)"
done

echo
echo "============================================================"
echo " MONOEXONIC CASCADE COMPLETE (v3)"
echo " Consensus compat files written ONLY to: ${MONO_FEELNC_OUT}"
echo " Next: REF_NAME=${REF_NAME} bash scripts/05L_classify_mono.sh"
echo "============================================================"
