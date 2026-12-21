#!/usr/bin/env bash
# 05i_codpot_consensus.sh - lncRNAs = candidates called non-coding by all four tools (CPAT, CNCI, CPC2, Pfam).
# Writes lncRNA_consensus.gtf, the vote matrix and a report.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
source "${SCRIPT_DIR}/05_codpot_common.sh"
check_conda_env
print_config

export CODPOT_TOOLS="${CODPOT_TOOLS:-cpat cnci cpc2 pfam}"

ids_file_for () {
    echo "${CODPOT_DIR}/minlen${2}/$1/$1_noncoding_ids.txt"
}

for ML in ${MINLENS}; do
    cp_banner "CONSENSUS | ref=${REF_NAME} minlen=${ML} | tools: ${CODPOT_TOOLS}"

    OUT_DIR="${CODPOT_DIR}/minlen${ML}/consensus"
    mkdir -p "${OUT_DIR}"
    FINAL_IDS="${OUT_DIR}/lncRNA_consensus_ids.txt"
    FINAL_GTF="${OUT_DIR}/lncRNA_consensus.gtf"
    REPORT="${OUT_DIR}/consensus_report.txt"
    MATRIX="${OUT_DIR}/vote_matrix.tsv"

    CAND_GTF="${CODPOT_INPUT_GTF:-${FEELNC_OUT}/minlen${ML}/candidates.filtered.gtf}"
    CAND_FA="$(cp_candidates_fa "${ML}")" || exit 1
    ALL_IDS="${OUT_DIR}/.all_ids.tmp"
    grep '^>' "${CAND_FA}" | sed 's/^>//; s/[ \t].*//' | sort -u > "${ALL_IDS}"
    N_CAND=$(wc -l < "${ALL_IDS}")

    PRESENT=()
    for tool in ${CODPOT_TOOLS}; do
        f="$(ids_file_for "${tool}" "${ML}")"
        if [[ -s "${f}" ]]; then
            PRESENT+=("${tool}")
        else
            cp_die "Missing vote for '${tool}': ${f}
        Run its script first, or drop it:  CODPOT_TOOLS=\"...\" bash 05i_codpot_consensus.sh
        A missing tool would loosen the filter, so this is an error."
        fi
    done

    ACC="${OUT_DIR}/.acc.tmp"
    first=1
    for tool in "${PRESENT[@]}"; do
        f="$(ids_file_for "${tool}" "${ML}")"
        if [[ ${first} -eq 1 ]]; then sort -u "${f}" > "${ACC}"; first=0
        else comm -12 "${ACC}" <(sort -u "${f}") > "${ACC}.n" && mv "${ACC}.n" "${ACC}"; fi
    done
    mv "${ACC}" "${FINAL_IDS}"
    N_FINAL=$(wc -l < "${FINAL_IDS}")

    {
        echo "=================================================================="
        echo " CODING-POTENTIAL CONSENSUS - ref=${REF_NAME} minlen=${ML}"
        echo " tools required to agree: ${PRESENT[*]}"
        echo "=================================================================="
        echo
        printf "%-8s %12s %8s\n" "tool" "non-coding" "%cand"
        echo "----------------------------------------"
        for tool in "${PRESENT[@]}"; do
            f="$(ids_file_for "${tool}" "${ML}")"
            n=$(wc -l < "${f}")
            printf "%-8s %12d %7.1f%%\n" "${tool}" "${n}" \
                "$(awk -v a="${n}" -v b="${N_CAND}" 'BEGIN{print (b?100*a/b:0)}')"
        done
        echo "----------------------------------------"
        printf "%-8s %12d %7.1f%%\n" "ALL" "${N_FINAL}" \
            "$(awk -v a="${N_FINAL}" -v b="${N_CAND}" 'BEGIN{print (b?100*a/b:0)}')"
        echo
        echo "candidates in : ${N_CAND}"
        echo
        echo "-- pairwise overlap (non-coding calls shared) --"
        for i in "${!PRESENT[@]}"; do
            for j in "${!PRESENT[@]}"; do
                [[ ${j} -le ${i} ]] && continue
                a="${PRESENT[$i]}"; b="${PRESENT[$j]}"
                n=$(comm -12 <(sort -u "$(ids_file_for "${a}" "${ML}")") \
                             <(sort -u "$(ids_file_for "${b}" "${ML}")") | wc -l)
                printf "  %-6s ∩ %-6s : %d\n" "${a}" "${b}" "${n}"
            done
        done
    } | tee "${REPORT}"

    {
        printf "transcript_id"
        for tool in "${PRESENT[@]}"; do printf "\t%s" "${tool}"; done
        printf "\tconsensus\n"
    } > "${MATRIX}"
    awk -v tools="${PRESENT[*]}" -v dir="${CODPOT_DIR}/minlen${ML}" '
        BEGIN {
            nt = split(tools, T, " ")
            for (t=1; t<=nt; t++) {
                f = dir "/" T[t] "/" T[t] "_noncoding_ids.txt"
                while ((getline line < f) > 0) if (line != "") vote[T[t] SUBSEP line] = 1
                close(f)
            }
        }
        { id=$1; all=1; row=id
          for (t=1; t<=nt; t++) { v = ((T[t] SUBSEP id) in vote) ? 1 : 0; row = row "\t" v; if (!v) all=0 }
          print row "\t" all
        }
    ' "${ALL_IDS}" >> "${MATRIX}"

    if [[ -s "${CAND_GTF}" ]]; then
        awk -v ids="${FINAL_IDS}" '
            BEGIN { while ((getline l < ids) > 0) if (l != "") keep[l]=1 }
            /^#/ { next }
            {
                if (match($0, /transcript_id "[^"]+"/)) {
                    t = substr($0, RSTART+15, RLENGTH-16)
                    if (t in keep) print
                }
            }
        ' "${CAND_GTF}" > "${FINAL_GTF}"
        cp_log "[CONS] GTF: ${FINAL_GTF} ($(awk '$3=="transcript"' "${FINAL_GTF}" | wc -l) transcripts)"
    fi
    rm -f "${ALL_IDS}"

    [[ "${N_FINAL}" -gt 0 ]] || cp_die "consensus is empty. Before treating this as a
        result, check ${MATRIX} - an id-format mismatch in one tool produces
        exactly this. Every tool's ids must be bare transcript_ids."

    COMP="${FEELNC_OUT}/minlen${ML}/comparison"
    mkdir -p "${COMP}"
    cp -f "${FINAL_IDS}" "${COMP}/ids_intersection.txt"
    [[ -s "${FINAL_GTF}" ]] && cp -f "${FINAL_GTF}" "${COMP}/lncRNA_intersection.gtf"
    cat > "${COMP}/PROVENANCE.txt" <<PROV
ids_intersection.txt / lncRNA_intersection.gtf were produced by
05i_codpot_consensus.sh, not by FEELnc codpot.

  consensus of : ${PRESENT[*]}
  candidates   : ${N_CAND}   (from ${CAND_GTF})
  lncRNAs      : ${N_FINAL}
  generated    : $(date '+%Y-%m-%d %H:%M:%S')
  canonical    : ${FINAL_IDS}

FEELnc codpot is not used. FEELnc is used only for FEELnc_filter (upstream)
and FEELnc_classifier (positional classes).
PROV
    cp_log "[CONS] compat: ${COMP}/ids_intersection.txt (for 06b)"

    cat <<EOF

------------------------------------------------------------
 CONSENSUS  ref=${REF_NAME} minlen=${ML}
 candidates      : ${N_CAND}
 lncRNAs         : ${N_FINAL}
 ids             : ${FINAL_IDS}
 gtf             : ${FINAL_GTF}
 vote matrix     : ${MATRIX}
 report          : ${REPORT}
------------------------------------------------------------
EOF
done

cat <<EOF

============================================================
 CODING-POTENTIAL CONSENSUS COMPLETE - ref=${REF_NAME}
============================================================

EOF
