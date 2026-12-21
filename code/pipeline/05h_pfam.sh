#!/usr/bin/env bash
# 05h_pfam.sh - Pfam domain search: six-frame translation of the candidates (transeq) and hmmsearch against
# Pfam-A; a transcript with a domain hit is called coding.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
source "${SCRIPT_DIR}/05_codpot_common.sh"
check_conda_env
print_config

export PFAM_DB="${PFAM_DB:-${C_ROOT}/pfamdb}"
export PFAM_ENV="${PFAM_ENV:-}"
PFAM_THREADS="${PFAM_THREADS:-${THREADS}}"

if [[ -n "${PFAM_ENV}" ]]; then
    CONDA_BIN="${CONDA_EXE:-conda}"
    "${CONDA_BIN}" env list 2>/dev/null | awk '{print $NF}' | grep -qx "${PFAM_ENV}" \
        || "${CONDA_BIN}" env list 2>/dev/null | grep -q "/${PFAM_ENV}\$" \
        || cp_die "conda env '${PFAM_ENV}' not found"
    PF_RUN=("${CONDA_BIN}" run -n "${PFAM_ENV}")
    cp_log "[PFAM] using conda env '${PFAM_ENV}'"
else
    PF_RUN=()
    command -v hmmsearch >/dev/null 2>&1 \
        || cp_die "hmmsearch (HMMER3) not found. conda create -n pfam_scan_env -c bioconda hmmer emboss -y
        then: export PFAM_ENV=pfam_scan_env"
    command -v transeq >/dev/null 2>&1 \
        || cp_die "transeq (EMBOSS) not found. conda install -c bioconda emboss -y"
fi

[[ -s "${PFAM_DB}/Pfam-A.hmm" ]] || cp_die "Pfam-A.hmm not found in ${PFAM_DB}
        see the INSTALL block at the top of this script"
for ext in h3f h3i h3m h3p; do
    [[ -s "${PFAM_DB}/Pfam-A.hmm.${ext}" ]] \
        || cp_die "Pfam-A.hmm.${ext} missing - run: cd ${PFAM_DB} && hmmpress Pfam-A.hmm"
done
[[ -s "${PFAM_DB}/Pfam-A.hmm.dat" ]] || cp_die "Pfam-A.hmm.dat missing in ${PFAM_DB}"

PFAM_NMODELS="$(grep -c '^NAME' "${PFAM_DB}/Pfam-A.hmm" 2>/dev/null || true)"
[[ "${PFAM_NMODELS:-0}" -gt 0 ]] \
    || cp_die "could not count profiles in ${PFAM_DB}/Pfam-A.hmm (grep '^NAME' returned 0)"
cp_log "[PFAM] Pfam-A profiles (for -Z): ${PFAM_NMODELS}"

for ML in ${MINLENS}; do
    cp_banner "Pfam | ref=${REF_NAME} minlen=${ML}"

    CAND_FA="$(cp_candidates_fa "${ML}")" || exit 1
    OUT_DIR="${CODPOT_DIR}/minlen${ML}/pfam"
    PEP="${OUT_DIR}/candidates_6frame.faa"
    RAW="${OUT_DIR}/pfam_hits.txt"
    CODING_IDS="${OUT_DIR}/pfam_coding_ids.txt"
    IDS="${OUT_DIR}/pfam_noncoding_ids.txt"
    mkdir -p "${OUT_DIR}"

    if [[ -s "${PEP}" && "${PEP}" -nt "${CAND_FA}" ]]; then
        cp_log "[SKIP] 6-frame peptides up to date: ${PEP}"
    else
        cp_log "[PFAM] transeq -frame 6 -clean ..."
        # -frame 6: all six reading frames; -clean: stop codons written as X
        "${PF_RUN[@]}" transeq -sequence "${CAND_FA}" -outseq "${PEP}" \
                       -frame 6 -clean -auto \
            || cp_die "transeq failed"
    fi
    [[ -s "${PEP}" ]] || cp_die "6-frame peptide FASTA empty: ${PEP}"
    cp_log "[PFAM] peptides: $(grep -c '^>' "${PEP}") (= 6 x candidates)"

    if [[ -s "${RAW}" && "${RAW}" -nt "${PEP}" ]]; then
        cp_log "[SKIP] hmmsearch output up to date: ${RAW}"
    else
        PFAM_NCHUNKS="${PFAM_NCHUNKS:-${PFAM_THREADS}}"
        CHUNK_DIR="${OUT_DIR}/chunks"
        rm -rf "${CHUNK_DIR}"; mkdir -p "${CHUNK_DIR}"
        cp_log "[PFAM] splitting ${PEP} into ${PFAM_NCHUNKS} chunks (whole records)"
        "${PF_RUN[@]}" seqkit split2 -p "${PFAM_NCHUNKS}" -O "${CHUNK_DIR}" "${PEP}" \
            >/dev/null 2>&1 || cp_die "seqkit split2 failed"

        mapfile -t CHUNKS < <(ls "${CHUNK_DIR}"/*.faa "${CHUNK_DIR}"/*.fasta \
                              "${CHUNK_DIR}"/*.fa "${CHUNK_DIR}"/*.part_* 2>/dev/null | sort -u)
        [[ "${#CHUNKS[@]}" -ge 1 ]] || cp_die "no chunks produced in ${CHUNK_DIR}"
        cp_log "[PFAM] ${#CHUNKS[@]} chunks; launching parallel hmmsearch (1 thread each, -Z ${PFAM_NMODELS}, --cut_ga)"

        STATUS_DIR="${CHUNK_DIR}/status"; mkdir -p "${STATUS_DIR}"
        i=0
        for ch in "${CHUNKS[@]}"; do
            i=$((i+1))
            (
                # --cut_ga: Pfam gathering thresholds; -Z: total number of Pfam models, so E-values do not depend on chunking
                "${PF_RUN[@]}" hmmsearch \
                    --cut_ga \
                    -Z "${PFAM_NMODELS}" \
                    --cpu 1 \
                    --domtblout "${ch}.domtbl" \
                    -o /dev/null \
                    "${PFAM_DB}/Pfam-A.hmm" \
                    "${ch}"
                echo "$?" > "${STATUS_DIR}/$(basename "${ch}").rc"
            ) &
        done
        wait

        FAILED=0
        for ch in "${CHUNKS[@]}"; do
            rc="$(cat "${STATUS_DIR}/$(basename "${ch}").rc" 2>/dev/null || echo missing)"
            if [[ "${rc}" != "0" ]]; then
                cp_log "[PFAM][ERROR] chunk $(basename "${ch}") exit=${rc}"
                FAILED=1
            elif [[ ! -f "${ch}.domtbl" ]]; then
                cp_log "[PFAM][ERROR] chunk $(basename "${ch}") produced no domtbl"
                FAILED=1
            fi
        done
        [[ "${FAILED}" -eq 0 ]] || cp_die "one or more hmmsearch chunks failed; not concatenating a
        partial result (a missing chunk would inflate the lncRNA set).
        Inspect ${STATUS_DIR} and ${CHUNK_DIR}, then re-run."

        cat "${CHUNK_DIR}"/*.domtbl > "${RAW}" || cp_die "concatenating chunk domtbl failed"
        cp_log "[PFAM] merged $(ls "${CHUNK_DIR}"/*.domtbl | wc -l) chunk tables -> ${RAW}"
        rm -rf "${CHUNK_DIR}"
    fi
    [[ -f "${RAW}" ]] || cp_die "hmmsearch produced no output: ${RAW}"

    awk '$0 !~ /^#/ && NF >= 1 { id=$1; sub(/_[1-6]$/,"",id); print id }' \
        "${RAW}" | sort -u > "${CODING_IDS}"
    N_CODING=$(wc -l < "${CODING_IDS}")
    cp_log "[PFAM] candidates with a significant domain (=CODING): ${N_CODING}"

    ALL_IDS="${OUT_DIR}/.all_candidate_ids.tmp"
    grep '^>' "${CAND_FA}" | sed 's/^>//; s/[ \t].*//' | sort -u > "${ALL_IDS}"
    comm -23 "${ALL_IDS}" "${CODING_IDS}" > "${IDS}"

    if [[ "${N_CODING}" -gt 0 ]]; then
        MAPPED=$(comm -12 "${CODING_IDS}" "${ALL_IDS}" | wc -l)
        [[ "${MAPPED}" -gt 0 ]] || cp_die "Pfam: none of the ${N_CODING} hit-ids map back to candidate ids.
        transeq probably rewrote the identifiers. Compare:
          head -2 ${CODING_IDS}
          head -2 ${ALL_IDS}"
        cp_log "[IDCHK] Pfam: ${MAPPED}/${N_CODING} hit-ids map back to candidates"
    else
        cp_log "[WARN] Pfam found ZERO domain-bearing candidates. Plausible for a
        well-filtered lncRNA candidate set, but verify ${RAW} is not empty
        because of a database/threshold problem before trusting it."
    fi
    rm -f "${ALL_IDS}"

    N="$(cp_write_ids "${IDS}" Pfam)" || exit 1
    N_CAND=$(grep -c '^>' "${CAND_FA}")
    cat <<EOF

------------------------------------------------------------
 Pfam  ref=${REF_NAME} minlen=${ML}
 candidates       : ${N_CAND}
 with domain      : ${N_CODING}   (=> coding, excluded)
 => NON-CODING    : ${N}  -> ${IDS}
------------------------------------------------------------
EOF
done

echo
echo "[DONE] Pfam - ref=${REF_NAME}"
