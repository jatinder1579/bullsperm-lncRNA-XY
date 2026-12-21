#!/usr/bin/env bash
# 04b_gffcompare.sh - gffcompare of the merged assembly against the reference annotation, for both minimum lengths.
# Transcripts with class code u (intergenic), x (antisense) or i (intronic) are written to candidates.gtf.

set -euo pipefail
SECONDS=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

check_conda_env
print_config

MIN_LEN_LIST=(100 200)
CANDIDATE_CODES=(u x i)

GFFCMP_BASE="${GFFCMP_DIR}"
LOG="${LOG_DIR}/04b_gffcompare_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "${LOG_DIR}" "${GFFCMP_BASE}"

echo "============================================================" | tee "${LOG}"
echo " Stage 4b started : $(date)"                                  | tee -a "${LOG}"
echo " Log              : ${LOG}"                                    | tee -a "${LOG}"
echo " Reference GTF    : ${GENOME_GTF}"                             | tee -a "${LOG}"
echo " MIN_LEN runs     : ${MIN_LEN_LIST[*]}"                       | tee -a "${LOG}"
echo " Candidate codes  : ${CANDIDATE_CODES[*]}"                    | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo ""                                                              | tee -a "${LOG}"

if ! command -v gffcompare &>/dev/null; then
    echo "[ERROR] gffcompare not found on PATH. Install with:"      | tee -a "${LOG}"
    echo "        conda install -n ${CONDA_ENV} -c bioconda gffcompare" | tee -a "${LOG}"
    exit 1
fi
echo "--- Tool versions ---"                                        | tee -a "${LOG}"
gffcompare --version 2>&1                                           | tee -a "${LOG}"
echo "--------------------"                                         | tee -a "${LOG}"
echo ""                                                             | tee -a "${LOG}"

CODES_REGEX=$(IFS='|'; echo "${CANDIDATE_CODES[*]}")

for MIN_LEN in "${MIN_LEN_LIST[@]}"; do

    RUN_TAG="minlen${MIN_LEN}"
    MERGED="${ASSEMBLY_DIR}/${RUN_TAG}/merged.gtf"
    OUT_DIR="${GFFCMP_BASE}/${RUN_TAG}"
    mkdir -p "${OUT_DIR}"

    echo "############################################################" | tee -a "${LOG}"
    echo " ${RUN_TAG}  ->  ${OUT_DIR}"                                    | tee -a "${LOG}"
    echo "############################################################" | tee -a "${LOG}"

    if [[ ! -f "${MERGED}" ]]; then
        echo "[ERROR] merged.gtf not found: ${MERGED}"                  | tee -a "${LOG}"
        continue
    fi

    cd "${OUT_DIR}"

    if [[ -f "${OUT_DIR}/gffcmp.annotated.gtf" \
          && "${OUT_DIR}/gffcmp.annotated.gtf" -nt "${MERGED}" \
          && "${OUT_DIR}/gffcmp.annotated.gtf" -nt "${GENOME_GTF}" ]]; then
        echo "[SKIP]  gffcmp.annotated.gtf is newer than inputs - reusing" | tee -a "${LOG}"
    else
        echo "[INFO]  Running gffcompare ..."                          | tee -a "${LOG}"
        rm -f "${OUT_DIR}"/gffcmp.* 2>/dev/null || true
        if ! gffcompare -r "${GENOME_GTF}" -o gffcmp "${MERGED}" 2>>"${LOG}"; then
            echo "[ERROR] gffcompare failed for ${RUN_TAG}"            | tee -a "${LOG}"
            exit 1
        fi
        [[ -s "${OUT_DIR}/gffcmp.annotated.gtf" ]] || {
            echo "[ERROR] gffcmp.annotated.gtf empty/missing"          | tee -a "${LOG}"; exit 1; }
        echo "[DONE]  gffcompare finished"                             | tee -a "${LOG}"
    fi

    echo ""                                                             | tee -a "${LOG}"
    echo "Class-code distribution:"                                     | tee -a "${LOG}"
    awk -F'class_code "' '
        /\ttranscript\t/ && NF>1 { split($2,a,"\""); print a[1] }
    ' gffcmp.annotated.gtf | sort | uniq -c | sort -rn \
        | tee class_code_distribution.txt | tee -a "${LOG}"
    echo ""                                                             | tee -a "${LOG}"

    awk -v codes_regex="^(${CODES_REGEX})$" -F'class_code "' '
        /\ttranscript\t/ && NF>1 {
            split($2, a, "\""); code = a[1]
            if (code ~ codes_regex) {
                split($0, b, "transcript_id \"")
                split(b[2], c, "\"")
                print c[1]
            }
        }
    ' gffcmp.annotated.gtf | sort -u > candidate_ids.txt

    N_CAND=$(wc -l < candidate_ids.txt)
    echo "[INFO]  Candidate transcripts (codes ${CANDIDATE_CODES[*]}): ${N_CAND}" \
        | tee -a "${LOG}"

    if [[ "${N_CAND}" -eq 0 ]]; then
        echo "[ERROR] Zero candidates extracted - inspect class_code_distribution.txt" \
            | tee -a "${LOG}"
        exit 1
    fi

    awk 'NR==FNR { keep[$1]=1; next }
         /transcript_id "/ {
             match($0, /transcript_id "[^"]+"/)
             tid = substr($0, RSTART+15, RLENGTH-16)
             if (keep[tid]) print
         }' candidate_ids.txt gffcmp.annotated.gtf > candidates.gtf

    N_TX=$(awk '$3=="transcript"' candidates.gtf | wc -l)
    N_EX=$(awk '$3=="exon"'       candidates.gtf | wc -l)
    echo "[DONE]  candidates.gtf : ${N_TX} transcripts, ${N_EX} exons" | tee -a "${LOG}"
    echo ""                                                             | tee -a "${LOG}"

done

echo ""                                                              | tee -a "${LOG}"
echo "============================================================" | tee -a "${LOG}"
echo " STAGE 4b COMPLETE"                                            | tee -a "${LOG}"
echo " Elapsed : $((SECONDS / 60)) min $((SECONDS % 60)) sec"       | tee -a "${LOG}"
echo ""                                                              | tee -a "${LOG}"
printf " %-9s │ %-50s │ %s\n" "Run" "candidates.gtf" "Transcripts"  | tee -a "${LOG}"
echo " ──────────┼────────────────────────────────────────────────────┼────────────" \
    | tee -a "${LOG}"
for MIN_LEN in "${MIN_LEN_LIST[@]}"; do
    CG="${GFFCMP_BASE}/minlen${MIN_LEN}/candidates.gtf"
    if [[ -f "${CG}" ]]; then
        T=$(awk '$3=="transcript"' "${CG}" | wc -l)
        printf " %-9s │ %-50s │ %s\n" "minlen${MIN_LEN}" "${CG}" "${T}" \
            | tee -a "${LOG}"
    else
        printf " %-9s │ %-50s │ %s\n" "minlen${MIN_LEN}" "NOT FOUND" "-" \
            | tee -a "${LOG}"
    fi
done
echo "============================================================" | tee -a "${LOG}"
