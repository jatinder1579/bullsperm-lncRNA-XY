#!/usr/bin/env bash
# cis_pair_concordance.sh - for each DE lncRNA, whether its cis-partner gene is also DE and in which direction.
# Run after cis_gene_join.sh.

set -uo pipefail
export LC_ALL=C

TAB=$(printf '\t')
RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

MIN_MATCH_PCT=5

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

probe_attr () {
    local gtf="$1"
    for attr in gene_name ref_gene_name cmp_ref_gene gene_id; do
        local n; n=$(head -20000 "${gtf}" | grep -c "${attr} \"" || true)
        [[ "${n}" -gt 0 ]] && { echo "${attr}"; return 0; }
    done
    return 1
}

REPORT="${OUT}/cis_pair_concordance.md"
TSV="${OUT}/cis_pair_concordance.tsv"
{
echo "# Cis-pair DE concordance - DE lncRNAs and their cis partner genes"
echo
echo "Both sides are the same contrast (Y_vs_X, numerator Y_sperm), so LFC"
echo "signs are directly comparable. 'concordant' = both padj<0.05 with the"
echo "same sign; 'discordant' = both significant, opposite signs."
echo
echo "Cis pairs come from FEELnc's own classification (isBest==1, within its"
echo "100 kb window) via cis_gene_join.sh -- no proximity logic is recomputed."
echo
} > "${REPORT}"
echo -e "ref\tarm\tminlen\tlnc_transcript\tpartner_gene\tdirection\ttype\tdistance\tlnc_lfc\tlnc_padj\tmrna_lfc\tmrna_padj\tclass" > "${TSV}"

for REF in brahmanY ARSUCD2; do
    for ARM in multi mono; do
        for ML in 200 100; do
            CIS="${OUT}/.cis_${REF}_${ARM}_${ML}.tsv"
            MRNA_TSV="${RES}/07_DE/${REF}/mRNA/minlen${ML}/results/Y_vs_X.tsv"
            GTF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.annotated.gtf"

            if [[ ! -s "${CIS}" ]]; then
                echo "[SKIP] ${REF}/${ARM}/min${ML}: ${CIS} missing - run cis_gene_join.sh first"; continue
            fi
            [[ -s "${MRNA_TSV}" && -s "${GTF}" ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: missing mRNA DE table or GTF"; continue; }

            if [[ "${ARM}" == "multi" ]]; then
                LNC_TSV="${RES}/07_DE/${REF}/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
            else
                LNC_TSV="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
            fi
            [[ -s "${LNC_TSV}" ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: missing lncRNA DE table"; continue; }

            ATTR=$(probe_attr "${GTF}") || { echo "[ERROR] ${GTF}: no gene-symbol attribute"; continue; }

            T2G="${OUT}/.conc_t2g_${REF}_${ML}.tsv"
            awk -F'\t' -v A="${ATTR}" '
                match($9,/transcript_id "[^"]+"/) {
                    t=substr($9,RSTART+15,RLENGTH-16)
                    re = A " \"[^\"]+\""
                    if (match($9,re)) {
                        g=substr($9,RSTART+length(A)+2,RLENGTH-length(A)-3)
                        if (g!="" && g!="-") print t"\t"g
                    }
                }' "${GTF}" | sort -u -k1,1 > "${T2G}"

            MID=$(col_idx "${MRNA_TSV}" "transcript_id")
            MPADJ=$(col_idx "${MRNA_TSV}" "padj")
            MLFC=$(col_idx "${MRNA_TSV}" "log2FoldChange_shrunk"); MLFC_SRC="log2FoldChange_shrunk"
            if [[ -z "${MLFC}" ]]; then MLFC=$(col_idx "${MRNA_TSV}" "log2FoldChange"); MLFC_SRC="log2FoldChange"; fi
            [[ -n "${MID}" && -n "${MPADJ}" && -n "${MLFC}" ]] || { echo "[ERROR] ${MRNA_TSV}: header missing columns"; continue; }

            GENE_DE="${OUT}/.conc_genede_${REF}_${ML}.tsv"
            awk -F'\t' -v ic="${MID}" -v lc="${MLFC}" -v pc="${MPADJ}" \
                'NR>1 && $pc!="NA" && $pc!="" {print $ic"\t"$lc"\t"$pc}' "${MRNA_TSV}" \
              | sort -k1,1 \
              | join -t "${TAB}" -1 1 -2 1 - "${T2G}" 2>/dev/null \
              | awk -F'\t' '{ g=$4; p=$3+0; if (!(g in bp) || p < bp[g]) { bp[g]=p; bl[g]=$2 } }
                            END { for (g in bp) print g"\t"bl[g]"\t"bp[g] }' \
              | sort -k1,1 > "${GENE_DE}"

            PARTNERS="${OUT}/.conc_partners_${REF}_${ARM}_${ML}.txt"
            cut -f2 "${CIS}" | sort -u > "${PARTNERS}"
            NP=$(wc -l < "${PARTNERS}" | tr -d ' ')
            NM=$(join -t "${TAB}" -1 1 -2 1 "${PARTNERS}" "${GENE_DE}" 2>/dev/null | wc -l | tr -d ' ')
            PCT=$(awk -v a="${NM}" -v b="${NP}" 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
            if [[ "${NP}" -eq 0 ]]; then
                echo "[SKIP] ${REF}/${ARM}/min${ML}: no partner genes in ${CIS}"; continue
            fi
            if awk -v p="${PCT}" -v m="${MIN_MATCH_PCT}" 'BEGIN{exit !(p < m)}'; then
                echo "[ABORT] ${REF}/${ARM}/min${ML}: only ${NM}/${NP} (${PCT}%) partner genes matched the"
                echo "        transcript->gene map built with attribute '${ATTR}'."
                echo "        This is an ID-SPACE MISMATCH, not a biological null. FEELnc's"
                echo "        partnerRNA_gene is probably in a different namespace than '${ATTR}'."
                echo "        Inspect and tell me which to map on:"
                echo "          head -3 ${CIS} | cut -f2"
                echo "          awk -F'\\t' '\$3==\"transcript\"{print \$9; exit}' ${GTF}"
                continue
            fi
            echo "[${REF}/${ARM}/min${ML}] partners=${NP} matched=${NM} (${PCT}%) | mRNA LFC col='${MLFC_SRC}'"

            LID=$(col_idx "${LNC_TSV}" "transcript_id")
            LPADJ=$(col_idx "${LNC_TSV}" "padj")
            LLFC=$(col_idx "${LNC_TSV}" "log2FoldChange_shrunk")
            [[ -z "${LLFC}" ]] && LLFC=$(col_idx "${LNC_TSV}" "log2FoldChange")
            [[ -n "${LID}" && -n "${LPADJ}" && -n "${LLFC}" ]] || { echo "[ERROR] ${LNC_TSV}: header missing columns"; continue; }

            LNC_DE="${OUT}/.conc_lncde_${REF}_${ARM}_${ML}.tsv"
            awk -F'\t' -v ic="${LID}" -v lc="${LLFC}" -v pc="${LPADJ}" \
                'NR>1 && $pc!="NA" && $pc!="" {print $ic"\t"$lc"\t"$pc}' "${LNC_TSV}" | sort -k1,1 > "${LNC_DE}"

            PAIRS="${OUT}/.conc_pairs_${REF}_${ARM}_${ML}.tsv"
            sort -k1,1 "${CIS}" \
              | join -t "${TAB}" -1 1 -2 1 - "${LNC_DE}" 2>/dev/null \
              | awk -F'\t' -v OFS='\t' '{ print $2, $1, $3, $4, $5, $8, $9 }' \
              | sort -k1,1 > "${PAIRS}"

            join -t "${TAB}" -1 1 -2 1 -a 1 -e "NA" \
                 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,2.2,2.3 \
                 "${PAIRS}" "${GENE_DE}" 2>/dev/null \
              | awk -F'\t' -v OFS='\t' -v R="${REF}" -v A="${ARM}" -v M="${ML}" '
                  {
                      pg=$1; lnc=$2; dir=$3; typ=$4; dist=$5; llfc=$6; lpadj=$7; mlfc=$8; mpadj=$9
                      lsig = (lpadj!="NA" && lpadj!="" && lpadj+0 < 0.05)
                      msig = (mpadj!="NA" && mpadj!="" && mpadj+0 < 0.05)
                      cls="untested"
                      if (mpadj=="NA" || mpadj=="") cls="untested"
                      else if (lsig && msig) cls = ((llfc+0)*(mlfc+0) > 0) ? "concordant" : "discordant"
                      else if (lsig && !msig) cls="lnc-only"
                      else cls="other"
                      print R,A,M,lnc,pg,dir,typ,dist,llfc,lpadj,mlfc,mpadj,cls
                  }' >> "${TSV}"
        done
    done
done

{
echo "## Summary by reference / arm / minlen"
echo
echo "| ref | arm | minlen | concordant | discordant | lnc-only | untested |"
echo "|---|---|---|---|---|---|---|"
awk -F'\t' 'NR>1 { k=$1"\t"$2"\t"$3; c[k","$13]++; seen[k]=1 }
    END { for (k in seen) printf "| %s | %d | %d | %d | %d |\n", k,
              c[k",concordant"]+0, c[k",discordant"]+0, c[k",lnc-only"]+0, c[k",untested"]+0 }' "${TSV}" \
  | sed 's/\t/ | /g' | sort
echo
echo "## Concordant pairs (both significant, same direction)"
echo
echo "| ref | arm | min | lncRNA | partner gene | dir | type | dist (bp) | lnc LFC | mRNA LFC |"
echo "|---|---|---|---|---|---|---|---|---|---|"
awk -F'\t' 'NR>1 && $13=="concordant" {
      printf "| %s | %s | %s | %s | %s | %s | %s | %s | %.2f | %.2f |\n",
             $1,$2,$3,$4,$5,$6,$7,$8,$9,$11 }' "${TSV}" | sort
echo
echo "**Caveats.** 'direction' (sense/antisense) is unreliable on this"
echo "unstranded library for any transcript lacking assigned strand -- see"
echo "the note in cis_gene_join.sh. Concordance here is correlational and"
echo "proximity-based; it does not establish that the lncRNA regulates the"
echo "partner. Multiple testing across pairs is not corrected -- both padj"
echo "values are already FDR-corrected within their own contrast, but the"
echo "pair-level selection is not."
} >> "${REPORT}"

echo
echo "Report : ${REPORT}"
echo "Table  : ${TSV}"
