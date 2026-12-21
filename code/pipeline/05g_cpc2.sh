#!/usr/bin/env bash
# 05g_cpc2.sh - CPC2 coding-potential calls on the candidate FASTA.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
source "${SCRIPT_DIR}/05_codpot_common.sh"
check_conda_env
print_config

export CPC_HOME="${CPC_HOME:-${C_ROOT}/CPC2_standalone-1.0.1}"
export CPC2_ENV="${CPC2_ENV:-}"
CPC2_PY="${CPC_HOME}/bin/CPC2.py"

CPC2_REVERSE="${CPC2_REVERSE:-1}"

[[ -s "${CPC2_PY}" ]] || cp_die "CPC2.py not found at ${CPC2_PY}
        wget https://github.com/gao-lab/CPC2_standalone/archive/refs/tags/v1.0.1.tar.gz
        tar zxvf v1.0.1.tar.gz -C ${C_ROOT}/
        (or: export CPC_HOME=/path/to/CPC2_standalone-1.0.1)"

if ! ls "${CPC_HOME}"/libs/libsvm/libsvm-*/svm-predict >/dev/null 2>&1; then
    cp_die "libsvm not compiled under ${CPC_HOME}/libs/libsvm
        cd ${CPC_HOME}/libs/libsvm && tar zxvf libsvm-3.18.tar.gz \\
          && cd libsvm-3.18 && make clean && make"
fi
for b in "${CPC_HOME}"/libs/libsvm/libsvm-*/svm-scale "${CPC_HOME}"/libs/libsvm/libsvm-*/svm-predict; do
    [[ -x "${b}" ]] && continue
    chmod +x "${b}" 2>/dev/null
    [[ -x "${b}" ]] || cp_die "${b} is not executable and chmod failed"
    cp_log "[CPC2] restored execute bit on ${b}"
done

if [[ -n "${CPC2_ENV}" ]]; then
    CONDA_BIN="${CONDA_EXE:-conda}"
    if "${CONDA_BIN}" env list 2>/dev/null | awk '{print $NF}' | grep -qE "(^|/)${CPC2_ENV}\$"; then
        CPC2_RUN=("${CONDA_BIN}" run -n "${CPC2_ENV}" python)
        cp_log "[CPC2] using conda env '${CPC2_ENV}'"
    else
        cp_die "conda env '${CPC2_ENV}' not found (unset CPC2_ENV to use the current env)"
    fi
else
    CPC2_RUN=(python)
    cp_log "[CPC2] using the active env - needs biopython"
    python -c 'import Bio' 2>/dev/null \
        || cp_die "biopython not importable. Either 'conda install -c bioconda biopython'
        or make a dedicated env and: export CPC2_ENV=cpc2_py3_env"
fi

for ML in ${MINLENS}; do
    cp_banner "CPC2 | ref=${REF_NAME} minlen=${ML}"

    CAND_FA="$(cp_candidates_fa "${ML}")" || exit 1
    OUT_DIR="${CODPOT_DIR}/minlen${ML}/cpc2"
    OUT_BASE="${OUT_DIR}/cpc2_out"
    IDS="${OUT_DIR}/cpc2_noncoding_ids.txt"
    mkdir -p "${OUT_DIR}"

    CPC2_ARGS=(-i "${CAND_FA}" -o "${OUT_BASE}")
    if [[ "${CPC2_REVERSE}" == "1" ]]; then
        # -r: also score the reverse strand (libraries are unstranded)
        CPC2_ARGS+=(-r)
        cp_log "[CPC2] reverse-strand check ENABLED (unstranded library)"
    else
        cp_log "[CPC2] reverse-strand check disabled (CPC2_REVERSE=0)"
    fi

    RES=""
    if [[ -s "${OUT_BASE}.txt" && "${OUT_BASE}.txt" -nt "${CAND_FA}" ]]; then RES="${OUT_BASE}.txt"
    elif [[ -s "${OUT_BASE}" && "${OUT_BASE}" -nt "${CAND_FA}" ]]; then RES="${OUT_BASE}"; fi

    if [[ -n "${RES}" ]]; then
        cp_log "[SKIP] CPC2 output up to date: ${RES}"
    else
        cp_log "[CPC2] running ..."
        ( cd "${CPC_HOME}" && "${CPC2_RUN[@]}" "${CPC2_PY}" "${CPC2_ARGS[@]}" ) \
            || cp_die "CPC2 failed"
        if   [[ -s "${OUT_BASE}.txt" ]]; then RES="${OUT_BASE}.txt"
        elif [[ -s "${OUT_BASE}"     ]]; then RES="${OUT_BASE}"
        else cp_die "CPC2 produced no result table at ${OUT_BASE}[.txt]"; fi
    fi
    cp_log "[CPC2] result table: ${RES}"

    awk -F'\t' -v OUT="${IDS}.tmp" '
        NR==1 {
            if (NF < 2) { print "[ERROR] CPC2 table is not tab-separated" > "/dev/stderr"; exit 1 }
            sub(/^#/,"",$1)
            for (i=1;i<=NF;i++) { k=tolower($i)
                if (k=="id")                     idc=i
                if (k ~ /coding_label|^label$/)  lc=i
            }
            if (!idc) idc=1
            if (!lc) { print "[ERROR] CPC2 table has no coding_label column" > "/dev/stderr"; exit 1 }
            next
        }
        NF==0 { next }
        {
            lab=tolower($lc)
            if (lab=="noncoding") { id=$idc; sub(/^>/,"",id); sub(/[ \t].*/,"",id); print id > OUT }
            seen[lab]++
        }
        END { for (l in seen) printf "[CPC2] %-10s %d\n", l, seen[l] > "/dev/stderr" }
    ' "${RES}" || cp_die "failed parsing ${RES}"

    [[ -s "${IDS}.tmp" ]] || cp_die "CPC2 parsed to zero non-coding ids - check ${RES}"
    mv "${IDS}.tmp" "${IDS}"
    N="$(cp_write_ids "${IDS}" CPC2)" || exit 1
    cp_check_ids_overlap "${IDS}" "${CAND_FA}" CPC2

    N_CAND=$(grep -c '^>' "${CAND_FA}")
    cat <<EOF

------------------------------------------------------------
 CPC2  ref=${REF_NAME} minlen=${ML}
 candidates    : ${N_CAND}
 reverse check : $([[ "${CPC2_REVERSE}" == "1" ]] && echo ON || echo OFF)
 => NON-CODING : ${N}  -> ${IDS}
------------------------------------------------------------
EOF
done

echo
echo "[DONE] CPC2 - ref=${REF_NAME}"
