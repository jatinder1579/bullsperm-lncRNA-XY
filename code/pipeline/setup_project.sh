#!/usr/bin/env bash
# setup_project.sh - creates the folder layout and checks that the required programs are installed. Run once.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REF_NAME=brahmanY source "${SCRIPT_DIR}/00_config.sh"
check_conda_env

echo "=== Checking the project folder ==="
if [[ ! -d "${H_ROOT}" ]]; then
    echo "[INFO] creating ${H_ROOT}"
    mkdir -p "${H_ROOT}" || {
        echo "[ERROR] Could not create ${H_ROOT}"; exit 1; }
fi
TEST="${H_ROOT}/.write_test_$$"
mkdir -p "${H_ROOT}" && touch "${TEST}" && rm "${TEST}" || { echo "[ERROR] ${H_ROOT} not writable"; exit 1; }
echo "[OK] ${H_ROOT} writable | C_ROOT free $(df -h "${C_ROOT}"|awk 'NR==2{print $4}') | H_ROOT free $(df -h "${H_ROOT}"|awk 'NR==2{print $4}')"

echo "=== Creating directories ==="
mkdir -p "${BASE_DIR}/code" "${LOG_DIR}" "${SCRATCH_DIR}" "${ALIGN_WORK}" \
         "${SRA_DIR}" "${FASTQ_DIR}" "${QC_PRE_DIR}" "${QC_POST_DIR}" "${TRIM_DIR}" \
         "${REF_DL_DIR}" "${CROSSREF_DIR}"

for ref in brahmanY ARSUCD2; do
    mkdir -p \
      "${REF_ROOT}/${ref}/hisat2_index" \
      "${C_ROOT}/reference_local/${ref}" \
      "${OUT_ROOT}/04_aligned/${ref}" \
      "${OUT_ROOT}/05_assembly/${ref}" \
      "${OUT_ROOT}/05b_gffcompare/${ref}" \
      "${OUT_ROOT}/06_feelnc/${ref}" \
      "${OUT_ROOT}/07_DE/${ref}/mRNA" \
      "${OUT_ROOT}/07_DE/${ref}/lncRNA"
done
echo "[OK] scaffold created"

echo "=== Validating tools ==="
TOOLS=(prefetch fasterq-dump fastqc multiqc pigz trim_galore cutadapt
       hisat2 hisat2-build hisat2_extract_splice_sites.py samtools
       stringtie gffcompare gffread datasets Rscript)
missing=0
for t in "${TOOLS[@]}"; do
    if command -v "$t" &>/dev/null; then echo "  [OK]   $t"
    else echo "  [MISS] $t"; missing=1; fi
done
[[ -f "${FEELNC_DIR}/scripts/FEELnc_filter.pl" ]] && echo "  [OK]   FEELnc" || { echo "  [MISS] FEELnc at ${FEELNC_DIR}"; missing=1; }
[[ $missing -eq 1 ]] && echo "[WARN] install missing tools before running" || echo "[OK] all tools present"
echo "=== setup done ==="
