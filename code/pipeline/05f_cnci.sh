#!/usr/bin/env bash
# 05f_cnci.sh - CNCI coding-potential calls on the candidate FASTA (-m ve: vertebrate model).

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
source "${SCRIPT_DIR}/05_codpot_common.sh"
check_conda_env
print_config

export CNCI_HOME="${CNCI_HOME:-${C_ROOT}/CNCI}"
export CNCI_ENV="${CNCI_ENV:-cnci_py2_env}"
CNCI_PY="${CNCI_HOME}/CNCI.py"

[[ -s "${CNCI_PY}" ]] || cp_die "CNCI.py not found at ${CNCI_PY}
        git clone https://github.com/www-bioinfo-org/CNCI.git ${CNCI_HOME}
        cd ${CNCI_HOME} && unzip libsvm-3.0.zip && cd libsvm-3.0 && make
        (or: export CNCI_HOME=/path/to/CNCI)"

if [[ ! -x "${CNCI_HOME}/libsvm-3.0/svm-predict" ]]; then
    cp_die "libsvm-3.0 not built at ${CNCI_HOME}/libsvm-3.0
        cd ${CNCI_HOME} && unzip libsvm-3.0.zip && cd libsvm-3.0 && make"
fi

CONDA_BIN="${CONDA_EXE:-conda}"
if "${CONDA_BIN}" env list 2>/dev/null | awk '{print $NF}' | grep -qE "(^|/)${CNCI_ENV}\$"; then
    CNCI_RUN=("${CONDA_BIN}" run -n "${CNCI_ENV}" python)
    cp_log "[CNCI] using conda env '${CNCI_ENV}' (python2.7)"
else
    cp_die "conda env '${CNCI_ENV}' not found. CNCI needs Python 2.7:
        conda create -n ${CNCI_ENV} -c conda-forge python=2.7 -y
        (or: export CNCI_ENV=<your py2.7 env>)"
fi

CNCI_THREADS="${CNCI_THREADS:-${THREADS}}"

for ML in ${MINLENS}; do
    cp_banner "CNCI | ref=${REF_NAME} minlen=${ML}"

    CAND_FA="$(cp_candidates_fa "${ML}")" || exit 1
    OUT_DIR="${CODPOT_DIR}/minlen${ML}/cnci"
    IDS="${OUT_DIR}/cnci_noncoding_ids.txt"
    INDEX="${OUT_DIR}/cnci.index"
    mkdir -p "${OUT_DIR}"

    if [[ -s "${INDEX}" && "${INDEX}" -nt "${CAND_FA}" ]]; then
        cp_log "[SKIP] CNCI index up to date: ${INDEX}"
    else
        cp_log "[CNCI] running (-m ve, -p ${CNCI_THREADS})"
        ( cd "${OUT_DIR}" && \
          "${CNCI_RUN[@]}" "${CNCI_PY}" \
              -f "${CAND_FA}" \
              -o cnci \
              -m ve \
              -p "${CNCI_THREADS}" ) \
          || cp_die "CNCI failed"

        if [[ ! -s "${INDEX}" ]]; then
            _idx="$(find "${OUT_DIR}" -maxdepth 2 -type f -iname 'cnci.index' -size +0 2>/dev/null | head -1)"
            if   [[ -n "${_idx}" ]]; then mv "${_idx}" "${INDEX}"
            elif [[ -s "${OUT_DIR}/cnci/cnci.index" ]]; then mv "${OUT_DIR}/cnci/cnci.index" "${INDEX}"
            elif [[ -s "${OUT_DIR}/cnci.index.index" ]]; then mv "${OUT_DIR}/cnci.index.index" "${INDEX}"
            else cp_die "CNCI produced no .index under ${OUT_DIR} - check its stdout above"; fi
        fi
        rm -rf "${OUT_DIR}/Temp" 2>/dev/null || true
    fi
    [[ -s "${INDEX}" ]] || cp_die "CNCI index missing: ${INDEX}"

    awk -F'\t' -v OUT="${IDS}.tmp" '
        NR==1 {
            if (NF < 2) { print "[ERROR] .index is not tab-separated" > "/dev/stderr"; exit 1 }
            for (i=1;i<=NF;i++) { k=tolower($i); if (k ~ /index/) lc=i; if (k ~ /transcript|^id$|name/ && !idc) idc=i }
            if (!idc) idc=1
            next
        }
        NF==0 { next }
        {
            if (!lc) {                      # no header match -> validate field 2
                v=tolower($2)
                if (v!="coding" && v!="noncoding") {
                    print "[ERROR] cannot locate CNCI label column; field2=\"" $2 "\"" > "/dev/stderr"
                    exit 1
                }
                lc=2
            }
            lab=tolower($lc)
            if (lab=="noncoding") { id=$idc; sub(/^>/,"",id); sub(/[ \t].*/,"",id); print id > OUT }
            seen[lab]++
        }
        END {
            for (l in seen) printf "[CNCI] %-10s %d\n", l, seen[l] > "/dev/stderr"
        }
    ' "${INDEX}" || cp_die "failed parsing ${INDEX}"

    [[ -s "${IDS}.tmp" ]] || cp_die "CNCI parsed to zero non-coding ids - check ${INDEX}"
    mv "${IDS}.tmp" "${IDS}"
    N="$(cp_write_ids "${IDS}" CNCI)" || exit 1
    cp_check_ids_overlap "${IDS}" "${CAND_FA}" CNCI

    N_CAND=$(grep -c '^>' "${CAND_FA}")
    cat <<EOF

------------------------------------------------------------
 CNCI  ref=${REF_NAME} minlen=${ML}
 candidates    : ${N_CAND}
 => NON-CODING : ${N}  -> ${IDS}
------------------------------------------------------------
EOF
done

echo
echo "[DONE] CNCI - ref=${REF_NAME}"
