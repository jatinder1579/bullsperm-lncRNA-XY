#!/usr/bin/env bash
# run_rarefaction_check.sh - runs rarefaction_detection_check.R for every reference, arm and length threshold
# (lncRNA and mRNA). COUNT_THRESHOLD sets the detection threshold (the article uses 5).

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OUT_ROOT="${OUT_ROOT:-${PROJECT_DIR:?}/results}"
export QC_ROOT="${QC_ROOT:-${PROJECT_DIR:?}/qc_report}"
export SAMPLE_SHEET="${SAMPLE_SHEET:-${PROJECT_DIR:?}/code/pipeline/sample_sheet.tsv}"
export PADJ_CUT="${PADJ_CUT:-0.05}"
export COUNT_THRESHOLD="${COUNT_THRESHOLD:-1}"
export MIN_REPS="${MIN_REPS:-2}"
export N_ITER="${N_ITER:-1000}"
export SEED="${SEED:-42}"
export ISOFORM_SCOPE="${ISOFORM_SCOPE:-all}"
export LFC_DIVERGENCE_CUT="${LFC_DIVERGENCE_CUT:-2}"

OUT_DIR="${QC_ROOT/#\~/$HOME}/rarefaction_check"
mkdir -p "${OUT_DIR}"
LOGFILE="${OUT_DIR}/run_log_$(date +%Y%m%d_%H%M%S).txt"

FAILED=()

run_one() {
    local desc="$1"; shift
    echo "=== ${desc} ==="
    if ! "$@"; then
        echo "*** FAILED: ${desc} ***"
        FAILED+=("${desc}")
    fi
    echo
}

{
    echo "Rarefaction check run started: $(date)"
    echo "N_ITER=${N_ITER}  COUNT_THRESHOLD=${COUNT_THRESHOLD}  MIN_REPS=${MIN_REPS}  SEED=${SEED}"
    echo "PADJ_CUT=${PADJ_CUT}  ISOFORM_SCOPE=${ISOFORM_SCOPE} (mRNA runs only)  LFC_DIVERGENCE_CUT=${LFC_DIVERGENCE_CUT}"
    echo

    echo "### lncRNA (8 runs) ###"
    for REF in brahmanY ARSUCD2; do
        for ARM in multi mono; do
            for MINLEN in 200 100; do
                run_one "REF=${REF} MOLECULE=lncRNA ARM=${ARM} MINLEN=${MINLEN}" \
                    env REF="${REF}" MOLECULE="lncRNA" ARM="${ARM}" MINLEN="${MINLEN}" \
                    Rscript "${SCRIPT_DIR}/rarefaction_detection_check.R"
            done
        done
    done

    echo "### mRNA (4 runs) ###"
    for REF in brahmanY ARSUCD2; do
        for MINLEN in 200 100; do
            run_one "REF=${REF} MOLECULE=mRNA MINLEN=${MINLEN}" \
                env REF="${REF}" MOLECULE="mRNA" MINLEN="${MINLEN}" \
                Rscript "${SCRIPT_DIR}/rarefaction_detection_check.R"
        done
    done

    echo "============================================================"
    N_FAILED=${#FAILED[@]}
    if [[ ${N_FAILED} -eq 0 ]]; then
        echo "All 12 combinations completed successfully."
    else
        echo "${N_FAILED} of 12 combinations FAILED:"
        printf '  %s\n' ${FAILED[@]+"${FAILED[@]}"}
    fi
    echo "Output in: ${OUT_DIR}/"
    echo "Run finished: $(date)"
} 2>&1 | tee "${LOGFILE}"

echo "Log saved to: ${LOGFILE}"
