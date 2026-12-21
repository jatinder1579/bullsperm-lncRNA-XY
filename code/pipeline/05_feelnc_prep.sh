#!/usr/bin/env bash
# 05_feelnc_prep.sh - local copy of the reference and the CPAT training sequences: all annotated lncRNAs and
# 5,000 annotated mRNAs chosen at random (shuf, seed 42).

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
check_conda_env
print_config

mkdir -p "${REF_LOCAL}"
echo "[PREP] Local reference dir: ${REF_LOCAL}"

for f in genome.fa genome.fa.fai annotation_stringtie.gtf; do
    if [[ -f "${REF_DIR}/${f}" && ! -f "${REF_LOCAL}/${f}" ]]; then
        echo "[CP] ${f}"; cp "${REF_DIR}/${f}" "${REF_LOCAL}/${f}"
    fi
done
[[ -f "${REF_LOCAL}/genome.fa.fai" ]] || samtools faidx "${REF_LOCAL}/genome.fa"

LGTF="${REF_LOCAL}/annotation_stringtie.gtf"

if ! grep -q 'transcript_biotype "' "${LGTF}"; then
    echo "[ERROR] ${LGTF} has NO transcript_biotype attribute."
    echo "        FEELnc (--biotype, training sets) and Stage 7 both require it."
    echo "        Root cause: 'gffread -T' strips it during GFF3->GTF conversion."
    echo "        Fix: rebuild the reference so it uses NCBI's genomic.gtf:"
    echo "               REF_NAME=${REF_NAME} bash 03a_build_reference.sh"
    echo "        Diagnose: REF_NAME=${REF_NAME} bash check_gtf_attrs.sh"
    exit 1
fi

if grep -q 'transcript_biotype "protein_coding"' "${LGTF}"; then
    MRNA_BT="protein_coding"
else
    MRNA_BT="mRNA"
fi
echo "[PREP] mRNA biotype value detected: ${MRNA_BT}"

if [[ ! -s "${REF_LOCAL}/annotation_lncRNA_only.fa" ]]; then
    echo "[TRAIN] extracting known lncRNAs"
    grep -E 'transcript_biotype "lnc_RNA"|transcript_biotype "lincRNA"' "${LGTF}" \
        > "${REF_LOCAL}/annotation_lncRNA_only.gtf" || true
    if [[ -s "${REF_LOCAL}/annotation_lncRNA_only.gtf" ]]; then
        gffread "${REF_LOCAL}/annotation_lncRNA_only.gtf" -g "${REF_LOCAL}/genome.fa" \
            -w "${REF_LOCAL}/annotation_lncRNA_only.fa"
        echo "[TRAIN] lncRNA FASTA: $(grep -c '>' "${REF_LOCAL}/annotation_lncRNA_only.fa") seqs"
    else
        echo "[ERROR] No transcript_biotype lnc_RNA/lincRNA found in ${LGTF}."
        echo "        05_feelnc.py HARD-REQUIRES annotation_lncRNA_only.fa and will exit."
        echo "        Root cause is almost always that 'gffread -T' dropped the"
        echo "        transcript_biotype attribute during GFF3->GTF conversion."
        echo "        Diagnose with:  REF_NAME=${REF_NAME} bash check_gtf_attrs.sh"
        echo "        Fix: rebuild the GTF from NCBI's genomic.gtf (which keeps"
        echo "             gene_id + transcript_biotype), or run shuffle-mode only."
        exit 1
    fi
fi

if [[ ! -s "${REF_LOCAL}/annotation_mRNA_sample5k.fa" ]]; then
    echo "[TRAIN] sampling 5000 mRNAs"
    KEEP_IDS="/tmp/keep_ids_${REF_NAME}.txt"
    awk -F'\t' '$3=="transcript"' "${LGTF}" | grep "transcript_biotype \"${MRNA_BT}\"" \
        | grep -oP 'transcript_id "[^"]+"' | awk -F'"' '{print $2}' \
        | sort -u | shuf -n 5000 --random-source=<(yes 42) > "${KEEP_IDS}" || true

    N_IDS=$(wc -l < "${KEEP_IDS}")
    echo "[TRAIN] sampled ${N_IDS} mRNA transcript ids (biotype=${MRNA_BT})"
    if [[ "${N_IDS}" -lt 100 ]]; then
        echo "[ERROR] Only ${N_IDS} mRNA transcripts found (need >=100)."
        echo "        codpot minnumtx=100; training would abort."
        echo "        Check that ${LGTF} contains transcript_biotype \"${MRNA_BT}\"."
        echo "        Diagnose:  REF_NAME=${REF_NAME} bash check_gtf_attrs.sh"
        exit 1
    fi

    awk 'NR==FNR{keep[$1]=1;next}
         /transcript_id "/{match($0,/transcript_id "[^"]+"/);
           tid=substr($0,RSTART+15,RLENGTH-16); if(keep[tid])print}' \
        "${KEEP_IDS}" "${LGTF}" > "${REF_LOCAL}/annotation_mRNA_sample5k.gtf"
    gffread "${REF_LOCAL}/annotation_mRNA_sample5k.gtf" -g "${REF_LOCAL}/genome.fa" \
        -w "${REF_LOCAL}/annotation_mRNA_sample5k.fa"
    NSEQ=$(grep -c '>' "${REF_LOCAL}/annotation_mRNA_sample5k.fa" 2>/dev/null || echo 0)
    echo "[TRAIN] mRNA FASTA: ${NSEQ} seqs"
    if [[ "${NSEQ}" -lt 100 ]]; then
        echo "[ERROR] mRNA training FASTA has only ${NSEQ} sequences (<100)."
        echo "        gffread produced too few sequences - check exon records exist."
        exit 1
    fi
fi

echo "[PREP] done for ${REF_NAME}"
