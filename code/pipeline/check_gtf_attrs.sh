#!/usr/bin/env bash
# check_gtf_attrs.sh - checks that the reference GTF has the attributes used later (transcript_id, gene_id,
# gene_name, transcript_biotype). Changes nothing.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

GTF="${GENOME_GTF}"
[[ -s "${GTF}" ]] || { echo "[ERROR] GTF not found: ${GTF}"; exit 1; }

ok(){   printf "  \033[32m[OK]\033[0m    %s\n" "$1"; }
bad(){  printf "  \033[31m[MISSING]\033[0m %s\n" "$1"; }
warn(){ printf "  \033[33m[WARN]\033[0m  %s\n" "$1"; }

echo "=================================================================="
echo " GTF ATTRIBUTE CHECK - ${REF_NAME}"
echo " ${GTF}"
echo "=================================================================="
echo
echo "Sample transcript line (attributes column):"
awk -F'\t' '$3=="transcript"{print "  "$9; exit}' "${GTF}"
echo
echo "Feature types present:"
awk -F'\t' '!/^#/{print "  "$3}' "${GTF}" | sort | uniq -c | sort -rn | head
echo
echo "Transcript count (feature==transcript):"
echo "  $(awk -F'\t' '$3=="transcript"' "${GTF}" | wc -l)"
echo

echo "--- Attributes required by downstream stages ---"
check_attr(){
    local n; n=$( { grep -c "$1 \"" "${GTF}" || true; } 2>/dev/null )
    if [[ "$n" -gt 0 ]]; then ok "$1  (${n} lines)  - needed by: $2"
    else bad "$1  - needed by: $2"; fi
}
check_attr "transcript_id"       "StringTie -G, gffcompare, tximport t_name"
check_attr "gene_id"             "featureCounts (default -g), some tools"
check_attr "gene_name"           "featureCounts fallback (-g gene_name)"
check_attr "transcript_biotype"  "FEELnc_filter --biotype, 05_feelnc_prep training sets"
check_attr "gbkey"               "(NCBI alt biotype key)"
echo

echo "--- Biotype values present (if any) ---"
if grep -q 'transcript_biotype "' "${GTF}"; then
    grep -o 'transcript_biotype "[^"]*"' "${GTF}" | sort | uniq -c | sort -rn | head -12 | sed 's/^/  /'
else
    warn "no transcript_biotype attribute at all"
    echo
    echo "  CONSEQUENCE:"
    echo "    * 05_feelnc_prep.sh cannot build annotation_lncRNA_only.fa  -> trained codpot dies"
    echo "    * 05_feelnc_prep.sh cannot build annotation_mRNA_sample5k.fa -> empty training set"
    echo "    * 05_feelnc.py FEELnc_filter --biotype transcript_biotype=mRNA matches nothing"
    echo
    echo "  FIX: rebuild the GTF preserving attributes. Options:"
    echo "    A) Use the NCBI GTF directly (not gffread-converted):"
    echo "         datasets download ... --include gtf"
    echo "       NCBI ships a genomic.gtf with gene_id + transcript_biotype intact."
    echo "    B) Convert with attribute retention:"
    echo "         gffread in.gff3 -T --keep-genes -o out.gtf"
    echo "    C) Derive biotype from the source GFF3 'gene_biotype'/'gbkey' fields."
fi
echo

echo "--- lncRNA training set availability (FEELnc trained mode) ---"
LNC=$( { grep -c -E 'transcript_biotype "(lnc_RNA|lincRNA)"' "${GTF}" || true; } 2>/dev/null )
MRNA=$( { grep -c 'transcript_biotype "mRNA"' "${GTF}" || true; } 2>/dev/null )
echo "  known lncRNA lines : ${LNC}"
echo "  known mRNA lines   : ${MRNA}"
if [[ "${LNC}" -eq 0 ]]; then
    warn "no known lncRNAs -> FEELnc 'trained' codpot mode not possible."
    echo "       05_feelnc.py will exit at its prerequisite check."
    echo "       Either fix the GTF (above) or run shuffle-mode only."
fi
echo "=================================================================="
