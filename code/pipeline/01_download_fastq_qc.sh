#!/usr/bin/env bash
# 01_download_fastq_qc.sh - downloads the 9 libraries listed in sample_sheet.tsv (prefetch, fasterq-dump),
# compresses them and runs FastQC and MultiQC. Run once; the reads are shared by both references.

set -uo pipefail
SECONDS=0
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
check_conda_env
print_config

LOG="${LOG_DIR}/01_download_fastq_qc_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "${LOG_DIR}" "${SRA_DIR}" "${FASTQ_DIR}" "${QC_PRE_DIR}" "${SCRATCH_DIR}"

echo "==== Stage 1 start $(date) ====" | tee "${LOG}"
prefetch --version    2>&1 | head -2 | tee -a "${LOG}"
fasterq-dump --version 2>&1 | head -2 | tee -a "${LOG}"
fastqc --version 2>&1 | head -1 | tee -a "${LOG}"

echo "=== STEP 1: prefetch + fasterq-dump ===" | tee -a "${LOG}"
while IFS=$'\t' read -r ACC CONDITION REPLICATE; do
    [[ "${ACC}" =~ ^# || -z "${ACC}" ]] && continue

    R1="${FASTQ_DIR}/${ACC}_1.fastq.gz"
    R2="${FASTQ_DIR}/${ACC}_2.fastq.gz"
    if [[ -f "${R1}" && -f "${R2}" ]]; then
        echo "[SKIP]  ${ACC} FASTQ exists" | tee -a "${LOG}"; continue
    fi

    SRA_FILE="${SRA_DIR}/${ACC}/${ACC}.sra"
    if [[ ! -f "${SRA_FILE}" ]]; then
        echo "[INFO]  prefetch ${ACC} (${CONDITION} ${REPLICATE})" | tee -a "${LOG}"
        prefetch --max-size 100g --output-directory "${SRA_DIR}" "${ACC}" 2>&1 | tee -a "${LOG}"
    fi
    [[ ! -f "${SRA_FILE}" ]] && SRA_FILE="${SRA_DIR}/${ACC}.sra"
    if [[ ! -f "${SRA_FILE}" ]]; then
        echo "[ERROR] prefetch did not produce .sra for ${ACC}" | tee -a "${LOG}"; continue
    fi

    echo "[INFO]  fasterq-dump ${ACC} (temp in SCRATCH_DIR)" | tee -a "${LOG}"
    # --split-files: read 1 and read 2 in separate files
    fasterq-dump --split-files --threads "${THREADS}" \
        --temp "${SCRATCH_DIR}" --outdir "${FASTQ_DIR}" "${SRA_FILE}" 2>&1 | tee -a "${LOG}"
    pigz -p "${THREADS}" "${FASTQ_DIR}/${ACC}_1.fastq" "${FASTQ_DIR}/${ACC}_2.fastq" 2>&1 | tee -a "${LOG}"
    echo "[DONE]  ${ACC}" | tee -a "${LOG}"
done < "${SAMPLE_SHEET}"

rm -rf "${SCRATCH_DIR:?}/"* 2>/dev/null || true

echo "=== STEP 2: FastQC + MultiQC (pre-trim) ===" | tee -a "${LOG}"
fastqc --threads "${THREADS}" --outdir "${QC_PRE_DIR}" --extract "${FASTQ_DIR}"/*.fastq.gz 2>&1 | tee -a "${LOG}"
multiqc "${QC_PRE_DIR}" --outdir "${QC_PRE_DIR}/MultiQC" \
    --filename "multiqc_stage1_pretrim" --force 2>&1 | tee -a "${LOG}"

echo "==== STAGE 1 COMPLETE - $((SECONDS/60)) min ====" | tee -a "${LOG}"
echo " FASTQs: ${FASTQ_DIR}/" | tee -a "${LOG}"
echo " QC    : ${QC_PRE_DIR}/MultiQC/multiqc_stage1_pretrim.html" | tee -a "${LOG}"
