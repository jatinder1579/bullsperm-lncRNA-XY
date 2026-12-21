#!/usr/bin/env bash
# 05_codpot_common.sh - functions shared by the coding-potential scripts (sourced): candidate FASTA (gffread -w),
# id checks and logging.

export CODPOT_DIR="${CODPOT_DIR:-${OUT_ROOT}/06_codpot/${REF_NAME}}"

export CPAT_MODEL_DIR="${CPAT_MODEL_DIR:-${C_ROOT}/cpat_model_cattle}"

export MINLENS="${MINLENS:-100 200}"

cp_log () { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
cp_die () { echo "[ERROR] $*" >&2; exit 1; }

cp_banner () {
    echo
    echo "############################################################"
    echo " $*"
    echo "############################################################"
}

cp_candidates_fa () {
    local ml="$1"
    local cand_gtf="${CODPOT_INPUT_GTF:-${FEELNC_OUT}/minlen${ml}/candidates.filtered.gtf}"
    local out_dir="${CODPOT_DIR}/minlen${ml}"
    local cand_fa="${out_dir}/candidates.fa"

    [[ -s "${cand_gtf}" ]] || cp_die "Missing filtered candidates: ${cand_gtf}
        Run the FEELnc_filter step first:
          REF_NAME=${REF_NAME} MINLEN=${ml} MODE=filter python3 scripts/05_feelnc.py
        (or: bash scripts/run_pipeline.sh 5filter)
        To score a different set instead: export CODPOT_INPUT_GTF=<path>"
    mkdir -p "${out_dir}"

    if [[ -s "${cand_fa}" && "${cand_fa}" -nt "${cand_gtf}" ]]; then
        echo "${cand_fa}"; return 0
    fi

    command -v gffread >/dev/null 2>&1 || cp_die "gffread not found"
    cp_log "[CAND] extracting cDNA: ${cand_gtf} -> ${cand_fa}" >&2

    local local_genome="${REF_LOCAL}/genome.fa"
    local use_genome="${GENOME_FA}"
    if [[ -s "${local_genome}" ]]; then
        use_genome="${local_genome}"
    else
        cp_log "[WARN] Local genome cache not found at ${local_genome}; using H_ROOT (slower)." >&2
    fi

    local raw="${out_dir}/.candidates.raw.fa"
    gffread -w "${raw}" -g "${use_genome}" "${cand_gtf}" \
        || cp_die "gffread -w failed on ${cand_gtf}"
    [[ -s "${raw}" ]] || cp_die "gffread produced an empty FASTA"

    awk 'BEGIN{RS=">"; ORS=""}
         NR>1 {
            hdr=$0; sub(/\n.*/,"",hdr); sub(/[ \t].*/,"",hdr);
            seq=$0; sub(/^[^\n]*\n/,"",seq); gsub(/[\n\r]/,"",seq);
            if (hdr != "" && seq ~ /[ACGTacgt]/) print ">"hdr"\n"seq"\n";
         }' "${raw}" > "${cand_fa}"
    rm -f "${raw}"

    [[ -s "${cand_fa}" ]] || cp_die "candidate FASTA empty after cleaning: ${cand_fa}"
    cp_log "[CAND] minlen${ml}: $(grep -c '^>' "${cand_fa}") sequences" >&2
    echo "${cand_fa}"
}

cp_write_ids () {
    local f="$1" tool="${2:-tool}"
    sort -u "${f}" -o "${f}"
    local n; n=$(wc -l < "${f}")
    [[ "${n}" -gt 0 ]] || cp_die "${tool} called ZERO non-coding candidates - implausible, investigate before continuing"
    echo "${n}"
}

cp_check_ids_overlap () {
    local ids="$1" fa="$2" tool="$3"
    local all="${ids}.allcand.tmp"
    grep '^>' "${fa}" | sed 's/^>//; s/[ \t].*//' | sort -u > "${all}"
    local hit; hit=$(comm -12 <(sort -u "${ids}") "${all}" | wc -l)
    local tot; tot=$(wc -l < "${ids}")
    rm -f "${all}"
    if [[ "${hit}" -eq 0 ]]; then
        cp_die "${tool}: none of its ${tot} ids match the candidate FASTA ids.
        This is an ID-format mismatch, not a biological result. Compare:
          head -2 ${ids}
          grep '^>' ${fa} | head -2"
    fi
    if awk -v h="${hit}" -v t="${tot}" 'BEGIN{ exit !(t > 0 && h < 0.95*t) }'; then
        cp_die "${tool}: only ${hit}/${tot} ids ($(awk -v h="${hit}" -v t="${tot}" 'BEGIN{printf "%.1f", 100*h/t}')%) match the candidate FASTA ids.
        A partial mismatch is an id-format problem, not a result: it shrinks the
        consensus while the counts in consensus_report.txt still look plausible.
        Fix the id parsing rather than lowering this threshold. Compare:
          head -2 ${ids}
          grep '^>' ${fa} | head -2"
    fi
    cp_log "[IDCHK] ${tool}: ${hit}/${tot} ids match candidate ids"
}
