#!/usr/bin/env bash
# 04_assembly_stringtie.sh - StringTie: assembly of each library guided by the reference annotation, merge of the
# 9 assemblies, then abundances of the merged transcripts in every library (-e -B, read later by tximport).
# Runs both minimum transcript lengths (100 and 200 nt).

set -euo pipefail

SECONDS=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

check_conda_env
print_config

case "${STRANDEDNESS}" in
    RF|rf)                 ST_STRAND="--rf" ;;
    FR|fr)                 ST_STRAND="--fr" ;;
    unstranded|none|"")    ST_STRAND=""     ;;
    *) echo "[ERROR] Unknown STRANDEDNESS='${STRANDEDNESS}' (RF|FR|unstranded)"; exit 1 ;;
esac
echo "[INFO] STRANDEDNESS=${STRANDEDNESS} -> StringTie flag: '${ST_STRAND:-<none>}'"
count_tx() { awk -F'\t' '$3=="transcript"' "$1" 2>/dev/null | wc -l; }

THREADS="${THREADS:-6}"
MIN_LEN_LIST=(100 200)
# per-library assembly: min coverage 1, min isoform fraction 0.01, max gap 50 bp, multi-mapping fraction 1.0
MIN_COV=1
MIN_ISO=0.01
MAX_GAP=50
MULTI=1.0

# merge: no FPKM/TPM filter, gap 250 bp
MERGE_MIN_FPKM=0
MERGE_MIN_TPM=0
MERGE_GAP=250

BAMSTAGE_ROOT="${C_ROOT}/.tmp_assembly_bam"
mkdir -p "${BAMSTAGE_ROOT}"
find "${BAMSTAGE_ROOT}" -maxdepth 1 -name "*.bam" -mmin +60 -delete 2>/dev/null
MIN_FREE_GB=30

check_headroom () {
    local need_gb=$(( ($1 / 1073741824) + 2 ))
    local free_gb
    free_gb=$(df --output=avail -BG "${C_ROOT}" 2>/dev/null | tail -1 | tr -dc '0-9')
    if [[ -z "${free_gb}" || "${free_gb}" -lt "${need_gb}" || "${free_gb}" -lt "${MIN_FREE_GB}" ]]; then
        echo "[ERROR] Insufficient C_ROOT space (have ${free_gb:-?}GB, need ~${need_gb}GB)" >&2
        return 1
    fi
    return 0
}

stage_bam () {
    local src="$1" local_bam="${BAMSTAGE_ROOT}/$(basename "$1")"
    local size
    size=$(stat -c%s "${src}") || { echo ""; return; }
    if ! check_headroom "${size}"; then echo ""; return; fi
    cp "${src}" "${local_bam}" || { echo ""; return; }
    echo "${local_bam}"
}

LOG="${LOG_DIR}/04_assembly_stringtie_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "${LOG_DIR}" "${ASSEMBLY_DIR}"

echo "============================================================" | tee "${LOG}"
echo " Stage 4 started : $(date)"                                   | tee -a "${LOG}"
echo " Log             : ${LOG}"                                     | tee -a "${LOG}"
echo " Strandedness    : ${STRANDEDNESS} (empirically determined; StringTie flag: '${ST_STRAND:-<none>}')"  | tee -a "${LOG}"
echo " MIN_LEN runs    : ${MIN_LEN_LIST[*]}"                        | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo ""                                                              | tee -a "${LOG}"

echo "--- Tool versions ---"                                         | tee -a "${LOG}"
stringtie --version 2>&1                                            | tee -a "${LOG}"
echo "--------------------"                                          | tee -a "${LOG}"
echo ""                                                              | tee -a "${LOG}"

for MIN_LEN in "${MIN_LEN_LIST[@]}"; do

    RUN_TAG="minlen${MIN_LEN}"
    RUN_DIR="${ASSEMBLY_DIR}/${RUN_TAG}"
    mkdir -p "${RUN_DIR}"

    echo "############################################################" | tee -a "${LOG}"
    echo " MIN_LEN = ${MIN_LEN} bp  ->  output dir: ${RUN_DIR}"         | tee -a "${LOG}"
    echo "############################################################" | tee -a "${LOG}"
    echo ""                                                              | tee -a "${LOG}"

    echo "=== [minlen${MIN_LEN}] STEP 1: Per-sample StringTie assembly ===" | tee -a "${LOG}"

    GTF_LIST_FILE="${RUN_DIR}/gtf_list.txt"
    > "${GTF_LIST_FILE}"

    while IFS=$'\t' read -r ACC CONDITION REPLICATE; do
        [[ "${ACC}" =~ ^# ]] && continue
        [[ -z "${ACC}" ]]    && continue

        BAM="${ALIGN_DIR}/${ACC}.sorted.bam"
        OUT_DIR="${RUN_DIR}/${ACC}"
        OUT_GTF="${OUT_DIR}/${ACC}.gtf"
        OUT_ABUNDANCE="${OUT_DIR}/${ACC}_abundance.tab"

        echo "[INFO]  Assembling ${ACC} (${CONDITION} ${REPLICATE}) [minlen=${MIN_LEN}]..." | tee -a "${LOG}"

        if [[ ! -f "${BAM}" ]]; then
            echo "[ERROR] BAM not found: ${BAM}"                        | tee -a "${LOG}"
            continue
        fi

        if [[ -f "${OUT_GTF}" ]]; then
            echo "[SKIP]  ${ACC} - GTF already exists"                  | tee -a "${LOG}"
            echo "${OUT_GTF}" >> "${GTF_LIST_FILE}"
            echo ""                                                      | tee -a "${LOG}"
            continue
        fi

        mkdir -p "${OUT_DIR}"

        LOCAL_BAM=$(stage_bam "${BAM}")
        if [[ -z "${LOCAL_BAM}" ]]; then
            echo "[ERROR] Could not stage BAM locally for ${ACC} - skipping" | tee -a "${LOG}"
            continue
        fi

        # -G guide annotation; -m minimum transcript length
        stringtie \
            "${LOCAL_BAM}" \
            -G "${GENOME_GTF}" \
            -o "${OUT_GTF}" \
            -A "${OUT_ABUNDANCE}" \
            -p "${THREADS}" \
            ${ST_STRAND} \
            -l "${ACC}" \
            -m "${MIN_LEN}" \
            -c "${MIN_COV}" \
            -f "${MIN_ISO}" \
            -g "${MAX_GAP}" \
            -M "${MULTI}" \
            2>> "${LOG}"

        rm -f "${LOCAL_BAM}"

        if [[ -f "${OUT_GTF}" ]]; then
            TX_COUNT=$(count_tx "${OUT_GTF}")
            echo "[DONE]  ${ACC} - ${TX_COUNT} transcripts assembled"   | tee -a "${LOG}"
            echo "${OUT_GTF}" >> "${GTF_LIST_FILE}"
        else
            echo "[ERROR] GTF not produced for ${ACC}"                   | tee -a "${LOG}"
        fi

        echo ""                                                          | tee -a "${LOG}"

    done < "${SAMPLE_SHEET}"

    echo "=== [minlen${MIN_LEN}] STEP 2: StringTie merge ===" | tee -a "${LOG}"

    MERGED_GTF="${RUN_DIR}/merged.gtf"

    echo "[INFO]  GTFs to merge:"                                       | tee -a "${LOG}"
    cat "${GTF_LIST_FILE}"                                              | tee -a "${LOG}"
    echo ""                                                             | tee -a "${LOG}"

    # -i keeps merged transcripts with retained introns
    stringtie --merge \
        -G "${GENOME_GTF}" \
        -o "${MERGED_GTF}" \
        -m "${MIN_LEN}" \
        -c 0 \
        -F "${MERGE_MIN_FPKM}" \
        -T "${MERGE_MIN_TPM}" \
        -f "${MIN_ISO}" \
        -g "${MERGE_GAP}" \
        -i \
        "${GTF_LIST_FILE}" \
        2>> "${LOG}"

    if [[ -f "${MERGED_GTF}" ]]; then
        TX_TOTAL=$(count_tx "${MERGED_GTF}")
        echo "[DONE]  Merged GTF: ${TX_TOTAL} transcripts"               | tee -a "${LOG}"
        echo "        (known/novel split: see Stage 4b class_code_distribution.txt)" | tee -a "${LOG}"
    else
        echo "[ERROR] Merged GTF not produced for minlen=${MIN_LEN}"    | tee -a "${LOG}"
        exit 1
    fi

    echo ""                                                              | tee -a "${LOG}"

    echo "=== [minlen${MIN_LEN}] STEP 3: Re-quantification against merged GTF ===" | tee -a "${LOG}"

    while IFS=$'\t' read -r ACC CONDITION REPLICATE; do
        [[ "${ACC}" =~ ^# ]] && continue
        [[ -z "${ACC}" ]]    && continue

        BAM="${ALIGN_DIR}/${ACC}.sorted.bam"
        OUT_DIR="${RUN_DIR}/${ACC}_requant"
        OUT_GTF="${OUT_DIR}/${ACC}_requant.gtf"
        OUT_ABUNDANCE="${OUT_DIR}/${ACC}_requant_abundance.tab"

        echo "[INFO]  Re-quantifying ${ACC} [minlen=${MIN_LEN}]..."     | tee -a "${LOG}"

        if [[ ! -f "${BAM}" ]]; then
            echo "[ERROR] BAM not found: ${BAM}"                        | tee -a "${LOG}"
            continue
        fi

        if [[ -f "${OUT_GTF}" ]]; then
            echo "[SKIP]  ${ACC} - already re-quantified"               | tee -a "${LOG}"
            echo ""                                                      | tee -a "${LOG}"
            continue
        fi

        mkdir -p "${OUT_DIR}"

        LOCAL_BAM=$(stage_bam "${BAM}")
        if [[ -z "${LOCAL_BAM}" ]]; then
            echo "[ERROR] Could not stage BAM locally for ${ACC} - skipping" | tee -a "${LOG}"
            continue
        fi

        # -e only the merged transcripts; -B Ballgown tables (t_data.ctab)
        stringtie \
            "${LOCAL_BAM}" \
            -G "${MERGED_GTF}" \
            -o "${OUT_GTF}" \
            -A "${OUT_ABUNDANCE}" \
            -p "${THREADS}" \
            ${ST_STRAND} \
            -e \
            -B \
            2>> "${LOG}"

        rm -f "${LOCAL_BAM}"

        if [[ -f "${OUT_GTF}" ]]; then
            TX_COUNT=$(count_tx "${OUT_GTF}")
            echo "[DONE]  ${ACC} - ${TX_COUNT} transcripts quantified"  | tee -a "${LOG}"
        else
            echo "[ERROR] Re-quantification GTF not produced for ${ACC}" | tee -a "${LOG}"
        fi

        echo ""                                                          | tee -a "${LOG}"

    done < "${SAMPLE_SHEET}"

    echo ""                                                              | tee -a "${LOG}"
    echo "------------------------------------------------------------" | tee -a "${LOG}"
    echo " minlen${MIN_LEN} complete"                                    | tee -a "${LOG}"
    echo " Assembly dir : ${RUN_DIR}/"                                   | tee -a "${LOG}"
    echo " Merged GTF   : ${MERGED_GTF}"                                 | tee -a "${LOG}"
    echo " Transcripts  : ${TX_TOTAL} total (known/novel: see Stage 4b)" | tee -a "${LOG}"
    echo "------------------------------------------------------------" | tee -a "${LOG}"
    echo ""                                                              | tee -a "${LOG}"

done

echo ""                                                              | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo " STAGE 4 COMPLETE - comparison across MIN_LEN thresholds"    | tee -a "${LOG}"
echo " Elapsed : $((SECONDS / 60)) min $((SECONDS % 60)) sec"      | tee -a "${LOG}"
echo ""                                                              | tee -a "${LOG}"
echo " Threshold │ Merged GTF                                       │ Transcripts"  | tee -a "${LOG}"
echo " ──────────┼──────────────────────────────────────────────────┼────────────" | tee -a "${LOG}"

for MIN_LEN in "${MIN_LEN_LIST[@]}"; do
    RUN_DIR="${ASSEMBLY_DIR}/minlen${MIN_LEN}"
    MERGED_GTF="${RUN_DIR}/merged.gtf"
    if [[ -f "${MERGED_GTF}" ]]; then
        T=$(count_tx "${MERGED_GTF}")
        printf " %-9s │ %-48s │ %s\n" \
            "${MIN_LEN} bp" "${MERGED_GTF}" "${T}" | tee -a "${LOG}"
    else
        printf " %-9s │ %-48s │ %s\n" \
            "${MIN_LEN} bp" "NOT FOUND" "-"                     | tee -a "${LOG}"
    fi
done

echo "============================================================" | tee -a "${LOG}"
