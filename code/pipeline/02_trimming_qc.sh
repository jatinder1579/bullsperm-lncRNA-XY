#!/usr/bin/env bash
# 02_trimming_qc.sh - adapter and quality trimming with Trim Galore, then FastQC and MultiQC on the trimmed reads.

SECONDS=0
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
check_conda_env
print_config

LOG="${LOG_DIR}/02_trimming_qc_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "${LOG_DIR}" "${TRIM_DIR}" "${QC_POST_DIR}"

echo "============================================================" | tee "${LOG}"
echo " Stage 2 started : $(date)" | tee -a "${LOG}"
echo " Log             : ${LOG}" | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo "" | tee -a "${LOG}"
echo "--- Tool versions ---" | tee -a "${LOG}"
trim_galore --version 2>&1 | head -1 | tee -a "${LOG}"
cutadapt --version 2>&1 | head -1 | tee -a "${LOG}"
fastqc --version 2>&1 | head -1 | tee -a "${LOG}"
multiqc --version 2>&1 | head -1 | tee -a "${LOG}"
echo "--------------------" | tee -a "${LOG}"
echo "" | tee -a "${LOG}"

echo "=== STEP 1: Trim Galore (paired-end trimming) ===" | tee -a "${LOG}"

while IFS=$'\t' read -r ACC CONDITION REPLICATE; do
    [[ "${ACC}" =~ ^# ]] && continue
    [[ -z "${ACC}" ]] && continue

    R1="${FASTQ_DIR}/${ACC}_1.fastq.gz"
    R2="${FASTQ_DIR}/${ACC}_2.fastq.gz"

    echo "[INFO]  Trimming ${ACC} (${CONDITION} ${REPLICATE}) ..." | tee -a "${LOG}"

    if [[ ! -f "${R1}" || ! -f "${R2}" ]]; then
        echo "[ERROR] FASTQ not found for ${ACC} - did Stage 1 complete?" | tee -a "${LOG}"
        echo "        Expected: ${R1}" | tee -a "${LOG}"
        continue
    fi

    T1="${TRIM_DIR}/${ACC}_1_val_1.fq.gz"
    T2="${TRIM_DIR}/${ACC}_2_val_2.fq.gz"
    if [[ -f "${T1}" && -f "${T2}" ]]; then
        echo "[SKIP]  ${ACC} already trimmed" | tee -a "${LOG}"
        continue
    fi

    # --quality 20: trim bases below Q20; --length 36: drop pairs with a read shorter than 36 nt
    trim_galore \
        --paired \
        --quality 20 \
        --length 36 \
        --cores "${THREADS}" \
        --fastqc \
        --fastqc_args "--outdir ${QC_POST_DIR} --extract" \
        --output_dir "${TRIM_DIR}" \
        "${R1}" "${R2}" \
        2>&1 | tee -a "${LOG}"

    echo "[DONE]  ${ACC} trimming complete" | tee -a "${LOG}"
    echo "" | tee -a "${LOG}"

done < "${SAMPLE_SHEET}"

echo "" | tee -a "${LOG}"
echo "=== STEP 2: MultiQC (post-trim) ===" | tee -a "${LOG}"

multiqc \
    "${QC_POST_DIR}" \
    "${TRIM_DIR}" \
    --outdir  "${QC_POST_DIR}/MultiQC" \
    --title   "${PROJECT_NAME} - Stage2 Post-Trim QC" \
    --filename "multiqc_stage2_posttrim" \
    --verbose \
    2>&1 | tee -a "${LOG}"

echo "" | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo " STAGE 2 COMPLETE" | tee -a "${LOG}"
echo " Elapsed : $((SECONDS / 60)) min $((SECONDS % 60)) sec" | tee -a "${LOG}"
echo "" | tee -a "${LOG}"
echo " Trimmed FASTQs : ${TRIM_DIR}/" | tee -a "${LOG}"
echo " Post-trim QC   : ${QC_POST_DIR}/MultiQC/multiqc_stage2_posttrim.html" | tee -a "${LOG}"
echo "" | tee -a "${LOG}"
echo " Trimmed file naming convention:" | tee -a "${LOG}"
echo "   SRRxxxxxxx_1_val_1.fq.gz  (trimmed R1)" | tee -a "${LOG}"
echo "   SRRxxxxxxx_2_val_2.fq.gz  (trimmed R2)" | tee -a "${LOG}"
echo "" | tee -a "${LOG}"
echo " -> Review post-trim MultiQC report" | tee -a "${LOG}"
echo " -> If adapter content is gone and quality holds, proceed to Stage 3" | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
