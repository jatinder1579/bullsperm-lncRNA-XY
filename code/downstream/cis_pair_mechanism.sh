#!/usr/bin/env bash
# cis_pair_mechanism.sh - DE lncRNA cis pairs by FEELnc type and direction: genic (sense, antisense, unknown
# strand) or intergenic (same strand, convergent, divergent, other). Run after cis_gene_join.sh.

set -uo pipefail
export LC_ALL=C

OUT="qc_report"
mkdir -p "${OUT}"

REPORT="${OUT}/cis_pair_mechanism.md"
TSV="${OUT}/cis_pair_mechanism.tsv"

{
echo "# DE lncRNA cis pairs by mechanism class"
echo
echo "Source: FEELnc classification (isBest==1) via cis_gene_join.sh."
echo
echo "**Strand reliability.** This library is unstranded; strand is inferred"
echo "from splice motifs only, so monoexonic transcripts have no reliable"
echo "strand. Classes below are split into STRAND-INDEPENDENT (safe to lead"
echo "with) and STRAND-DEPENDENT (report cautiously, and never for the"
echo "mono-exonic arm without saying so explicitly)."
echo
} > "${REPORT}"

echo -e "ref\tarm\tminlen\tmech_class\tstrand_dependent\tn_pairs\tn_lncRNAs\tn_partner_genes" > "${TSV}"

for REF in brahmanY ARSUCD2; do
    for ARM in multi mono; do
        for ML in 200 100; do
            CIS="${OUT}/.cis_${REF}_${ARM}_${ML}.tsv"
            [[ -s "${CIS}" ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: ${CIS} missing (run cis_gene_join.sh)"; continue; }

            awk -F'\t' -v OFS='\t' -v R="${REF}" -v A="${ARM}" -v M="${ML}" '
                {
                    # 'sub' is an awk function name, hence 'sbt'
                    lnc=$1; pg=$2; dir=tolower($3); typ=tolower($4); sbt=tolower($6)
                    cls="unclassified"; sd=1
                    # test 'intergenic' before 'genic' (substring)
                    if (typ ~ /intergenic/) {
                        if (sbt ~ /divergent/)       { cls="intergenic_divergent";  sd=1 }
                        else if (sbt ~ /convergent/) { cls="intergenic_convergent"; sd=1 }
                        else if (sbt ~ /same_strand/){ cls="intergenic_same_strand";sd=1 }
                        else                         { cls="intergenic_other";      sd=0 }
                    } else if (typ ~ /genic/) {
                        if (dir ~ /antisense/)   { cls="genic_antisense"; sd=1 }
                        else if (dir ~ /sense/)  { cls="genic_sense";     sd=1 }
                        else                     { cls="genic_unknown_strand"; sd=0 }
                    }
                    key=cls
                    n[key]++
                    lset[key","lnc]=1
                    gset[key","pg]=1
                    sdep[key]=sd
                }
                END {
                    for (k in n) {
                        nl=0; ng=0
                        for (x in lset) { split(x,p,","); if (p[1]==k) nl++ }
                        for (x in gset) { split(x,p,","); if (p[1]==k) ng++ }
                        print R,A,M,k,sdep[k],n[k],nl,ng
                    }
                }' "${CIS}" >> "${TSV}"

            NP=$(wc -l < "${CIS}" | tr -d ' ')
            echo "[${REF}/${ARM}/min${ML}] ${NP} cis pairs classified"
        done
    done
done

{
echo "## Strand-INDEPENDENT classes (report these with confidence)"
echo
echo "| ref | arm | min | class | pairs | lncRNAs | partner genes |"
echo "|---|---|---|---|---|---|---|"
awk -F'\t' 'NR>1 && $5==0 { printf "| %s | %s | %s | %s | %s | %s | %s |\n",$1,$2,$3,$4,$6,$7,$8 }' "${TSV}" | sort
echo
echo "## Strand-DEPENDENT classes (unstranded library - read cautiously)"
echo
echo "| ref | arm | min | class | pairs | lncRNAs | partner genes |"
echo "|---|---|---|---|---|---|---|"
awk -F'\t' 'NR>1 && $5==1 { printf "| %s | %s | %s | %s | %s | %s | %s |\n",$1,$2,$3,$4,$6,$7,$8 }' "${TSV}" | sort
echo
echo "**Reading this.** For the mono-exonic arm in particular, every"
echo "strand-dependent class rests on a strand call that StringTie could not"
echo "make from splice motifs (there are none in a single-exon transcript)."
echo "Those rows should not be quoted as mechanism evidence. The"
echo "strand-independent table is the defensible one."
} >> "${REPORT}"

echo
echo "Report : ${REPORT}"
echo "Table  : ${TSV}"
