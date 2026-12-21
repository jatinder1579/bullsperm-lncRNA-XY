#!/usr/bin/env bash
# sample_gradient_and_unique.sh - (A) mean abundance of X- and Y-linked transcripts in X_sperm, unsorted and
# Y_sperm; (B) transcripts detected in one condition only. Run from PROJECT_DIR.

set -uo pipefail

TABCH=$(printf '\t')

RES="${PROJECT_DIR:?}/results"
SHEET="${SHEET:-${PROJECT_DIR:?}/code/pipeline/sample_sheet.tsv}"
OUT="qc_report"
mkdir -p "${OUT}"

[[ -s "${SHEET}" ]] || { echo "[ERROR] sample sheet not found: ${SHEET}"; exit 1; }

BRAHMANY_X="NC_040105.1"; BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1";  ARSUCD2_Y="NC_082638.1"

declare -A COND
while IFS="${TABCH}" read -r acc cond rep; do
    [[ "${acc}" =~ ^# ]] && continue
    [[ -z "${acc}" ]] && continue
    COND["${acc}"]="${cond}"
done < "${SHEET}"
[[ "${#COND[@]}" -gt 0 ]] || { echo "[ERROR] parsed 0 samples from ${SHEET} -- check its format"; exit 1; }
echo "[SHEET] parsed ${#COND[@]} samples"

GRAD_MD="${OUT}/expression_gradient.md"
if [[ -s "${GRAD_MD}" ]] && grep -q '^NOTE:' "${GRAD_MD}" 2>/dev/null; then
    _bak="${GRAD_MD}.manual_$(date +%Y%m%d_%H%M%S)"
    cp -p "${GRAD_MD}" "${_bak}"
    echo "[WARN] ${GRAD_MD} contains hand-written NOTE blocks this script cannot"
    echo "[WARN] regenerate. Saved as ${_bak} before overwriting."
    echo "[WARN] Re-apply the annotations, or restore that file, before citing this report."
fi
UNIQ_MD="${OUT}/unique_transcripts.md"
UNIQ_TSV="${OUT}/unique_transcripts_summary.tsv"
echo -e "ref\tminlen\ttotal_unfiltered\tstrict_unique_X\tstrict_unique_Y\tcommon\tstrict_unclassified\tpermissive_unique_X\tpermissive_unique_Y\tneither\tpct_strict_unique_X\tpct_strict_unique_Y\tpct_common\tpct_strict_unclassified\tpct_permissive_unique_X\tpct_permissive_unique_Y\tpct_neither\tshared_by_arms" > "${UNIQ_TSV}"

{
echo "# X/Y-linked expression gradient across sample types"
echo
echo "For X-linked and Y-linked transcripts, mean normalized (DESeq2"
echo "size-factor) expression per condition. Expected: X-linked transcripts"
echo "X_sperm > unsorted > Y_sperm; Y-linked the reverse. This is a"
echo "sorting-CONSISTENCY check, not a purity measurement -- Umar et al."
echo "report ~90% sort purity directly from flow cytometry, which is"
echo "stronger evidence than anything derivable here. Sperm carry degraded,"
echo "transcriptionally-quiescent residual RNA, so treat this as qualitative"
echo "support only."
echo
echo "NOTE: the pass/fail column tests only the X_sperm vs Y_sperm"
echo "DIRECTION. unsorted is reported for context but is not required to"
echo "be intermediate -- in this dataset it is systematically the highest"
echo "group across transcript classes, plausibly reflecting RNA degradation"
echo "in the flow-sorted fractions (Hoechst staining, laser exposure, high"
echo "pressure) relative to the untouched control, rather than anything"
echo "about sort quality."
echo
} > "${GRAD_MD}"

{
echo "# Unique vs common transcripts (X_sperm vs Y_sperm), Umar et al.-style"
echo
echo "Two definitions, reported side by side:"
echo
echo "- STRICT: 'unique to X_sperm' = raw count > 0 in ALL X_sperm replicates"
echo "  AND == 0 in ALL Y_sperm replicates (symmetric for Y). Conservative;"
echo "  leaves a middle ground (detected in SOME but not all replicates of"
echo "  one group) unclassified -- that gap is reported explicitly as"
echo "  'strict_unclassified' rather than left to make the other categories"
echo "  look complete. At n=3 replicates with this dataset's depth spread,"
echo "  this middle ground is large (roughly a quarter to a third of"
echo "  transcripts) -- STRICT numbers alone understate how many"
echo "  transcripts show any group-specific signal."
echo "- PERMISSIVE: 'unique to X_sperm' = detected (>0) in AT LEAST ONE"
echo "  X_sperm replicate AND in ZERO Y_sperm replicates (symmetric for Y)."
echo "  No middle ground -- COMMON + PERMISSIVE_X + PERMISSIVE_Y + NEITHER"
echo "  sum to the total by construction. This is the closer analog to"
echo "  Umar et al.'s reported 16% unique-X / 20.7% unique-Y / 63.3% common"
echo "  (their original study does not state a replicate threshold)."
echo "- COMMON: detected (>0) in at least one replicate of BOTH groups"
echo "  (identical under both definitions)."
echo "- NEITHER (permissive only): detected in zero replicates of both"
echo "  groups."
echo
echo "unsorted excluded from this X-vs-Y classification, matching the"
echo "comparison the original study reports."
echo
echo "SCOPE: computed from the UNFILTERED, pre-molecule-split raw counts"
echo "matrix, which is the SAME underlying transcriptome for every"
echo "arm/molecule combination sharing a reference+minlen (the mono/multi"
echo "split happens downstream of assembly, at FEELnc classification, not"
echo "at StringTie merge). This is therefore ONE genome-wide figure per"
echo "reference+minlen, computed once and reported once below -- an earlier"
echo "version computed and printed it separately under six labels (one per"
echo "arm/molecule), which made one measurement look like six different"
echo "findings. The arms/molecules sharing each figure are listed in its"
echo "heading. A checksum guard skips (with a warning, not a silent reuse)"
echo "if a later arm's raw-counts file turns out not to be identical to the"
echo "one already used for that reference+minlen."
echo
} > "${UNIQ_MD}"

process_matrix () {
    local REF="$1" ARM="$2" ML="$3" MATRIX="$4" CONS_GTF="$5" XACC="$6" YACC="$7" MOL="$8"
    local LABEL="${REF} - ${MOL} ${ARM}-exonic - minlen${ML}"

    [[ -s "${MATRIX}" ]]   || { echo "[SKIP] ${REF}/${ARM}/min${ML}: matrix missing"; return; }
    [[ -s "${CONS_GTF}" ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: consensus GTF missing"; return; }

    mapfile -t HDR < <(head -1 "${MATRIX}" | tr '\t' '\n')
    local NS=${#HDR[@]}

    local X_COLS="" Y_COLS="" UNSORT_COLS=""
    for i in "${!HDR[@]}"; do
        local samp="${HDR[$i]}"
        local datacol=$(( i + 2 ))
        local c="${COND[$samp]:-}"
        case "${c}" in
            X_sperm)  X_COLS+="${datacol},"  ;;
            Y_sperm)  Y_COLS+="${datacol},"  ;;
            unsorted) UNSORT_COLS+="${datacol}," ;;
            *) echo "  [WARN] sample '${samp}' in matrix header has no/unknown condition ('${c}') -- ignored" ;;
        esac
    done
    X_COLS="${X_COLS%,}"; Y_COLS="${Y_COLS%,}"; UNSORT_COLS="${UNSORT_COLS%,}"
    if [[ -z "${X_COLS}" || -z "${Y_COLS}" ]]; then
        echo "[SKIP] ${REF}/${ARM}/min${ML}: could not resolve X_sperm/Y_sperm columns"; return
    fi

    local CHR="${OUT}/.grad_chr_${REF}_${MOL}_${ARM}_${ML}.tsv"
    awk -F'\t' 'match($9,/transcript_id "[^"]+"/){
        t=substr($9,RSTART+15,RLENGTH-16); print t"\t"$1 }' "${CONS_GTF}" | sort -u -k1,1 > "${CHR}"

    local GX="${X_COLS}" GY="${Y_COLS}" GU="${UNSORT_COLS}"
    awk -F'\t' -v XCOLS="${GX}" -v YCOLS="${GY}" -v UCOLS="${GU}" \
        -v CHRF="${CHR}" -v XACC="${XACC}" -v YACC="${YACC}" '
        BEGIN {
            nx=split(XCOLS,xc,","); ny=split(YCOLS,yc,",")
            nu=split(UCOLS,uc,",")
            while ((getline l < CHRF) > 0) { split(l,a,"\t"); chr[a[1]]=a[2] }
        }
        NR==1 { next }
        {
            id=$1; c=chr[id]; if (c=="") next
            xs=0; for(i=1;i<=nx;i++) xs+=$(xc[i]+0)
            ys=0; for(i=1;i<=ny;i++) ys+=$(yc[i]+0)
            us=0; for(i=1;i<=nu;i++) us+=$(uc[i]+0)
            xm=xs/nx; ym=ys/ny; um=(nu>0? us/nu : -1)
            if (c==XACC) { nX++; sXx+=xm; sXy+=ym; sXu+=um }
            else if (c==YACC) { nY++; sYx+=xm; sYy+=ym; sYu+=um }
        }
        END {
            printf "X_LINKED\t%d\t%.3f\t%.3f\t%.3f\n", nX+0, (nX>0?sXx/nX:0), (nX>0?sXu/nX:0), (nX>0?sXy/nX:0)
            printf "Y_LINKED\t%d\t%.3f\t%.3f\t%.3f\n", nY+0, (nY>0?sYx/nY:0), (nY>0?sYu/nY:0), (nY>0?sYy/nY:0)
        }' "${MATRIX}" > "${OUT}/.grad_result_${REF}_${MOL}_${ARM}_${ML}.tsv"

    {
        echo "## ${LABEL}"
        echo
        echo "| class | n transcripts | mean X_sperm | mean unsorted | mean Y_sperm | X-vs-Y direction correct? |"
        echo "|---|---|---|---|---|---|"
        while IFS="${TABCH}" read -r cls n mx mu my; do
            local dir="?"
            if [[ "${n}" -eq 0 ]]; then
                dir="n/a (0 transcripts in this class)"
            elif [[ "${cls}" == "X_LINKED" ]]; then
                dir=$(awk -v a="$mx" -v c="$my" 'BEGIN{print (a>c) ? "yes (X>Y as expected)" : "NO (X<=Y)"}')
            else
                dir=$(awk -v a="$mx" -v c="$my" 'BEGIN{print (c>a) ? "yes (Y>X as expected)" : "NO (Y<=X)"}')
            fi
            echo "| ${cls} | ${n} | ${mx} | ${mu} | ${my} | ${dir} |"
        done < "${OUT}/.grad_result_${REF}_${MOL}_${ARM}_${ML}.tsv"
        echo
    } >> "${GRAD_MD}"

    echo "[${REF}/${MOL}/${ARM}/min${ML}] gradient done"
}

declare -A UNIQ_DONE_KEY
declare -A UNIQ_DONE_MD5
declare -A UNIQ_DONE_LABELS

register_unique_common () {
    local REF="$1" ML="$2" RAWMATRIX="$3" ARMLABEL="$4"
    local KEY="${REF}_${ML}"

    if [[ -n "${UNIQ_DONE_KEY[$KEY]:-}" ]]; then
        if [[ -s "${RAWMATRIX}" ]] && command -v md5sum >/dev/null 2>&1; then
            local M2; M2=$(md5sum "${RAWMATRIX}" | awk '{print $1}')
            if [[ "${M2}" != "${UNIQ_DONE_MD5[$KEY]}" ]]; then
                echo "  [WARN] ${ARMLABEL}: raw_counts_all.tsv for ${REF} min${ML} differs from the copy already used for this reference+minlen (md5 mismatch) -- NOT assuming it's the same genome-wide figure. Skipping (report this - the shared-matrix assumption may no longer hold)."
                return
            fi
        fi
        UNIQ_DONE_LABELS[$KEY]="${UNIQ_DONE_LABELS[$KEY]}, ${ARMLABEL}"
        return
    fi

    if [[ ! -s "${RAWMATRIX}" ]]; then
        echo "  [WARN] unfiltered matrix missing (${RAWMATRIX}); skipping unique/common for ${REF} min${ML}"
        return
    fi

    mapfile -t UHDR < <(head -1 "${RAWMATRIX}" | tr '\t' '\n')
    local UX_COLS="" UY_COLS=""
    for i in "${!UHDR[@]}"; do
        local usamp="${UHDR[$i]}"; local udc=$(( i + 2 )); local uc2="${COND[$usamp]:-}"
        case "${uc2}" in
            X_sperm) UX_COLS+="${udc}," ;;
            Y_sperm) UY_COLS+="${udc}," ;;
        esac
    done
    UX_COLS="${UX_COLS%,}"; UY_COLS="${UY_COLS%,}"
    if [[ -z "${UX_COLS}" || -z "${UY_COLS}" ]]; then
        echo "  [WARN] could not resolve X/Y columns in ${RAWMATRIX}; skipping unique/common for ${REF} min${ML}"
        return
    fi

    awk -F'\t' -v XCOLS="${UX_COLS}" -v YCOLS="${UY_COLS}" '
        BEGIN { nx=split(XCOLS,xc,","); ny=split(YCOLS,yc,",") }
        NR==1 { next }
        {
            xall=1; for(i=1;i<=nx;i++) if ($(xc[i]+0)+0 <= 0) xall=0
            xany=0; for(i=1;i<=nx;i++) if ($(xc[i]+0)+0 > 0) xany=1
            yall=1; for(i=1;i<=ny;i++) if ($(yc[i]+0)+0 <= 0) yall=0
            yany=0; for(i=1;i<=ny;i++) if ($(yc[i]+0)+0 > 0) yany=1
            total++
            if (xany && yany) common++
            else if (xany && !yany) { permX++; if (xall) strictX++ }
            else if (yany && !xany) { permY++; if (yall) strictY++ }
            else neither++
        }
        END {
            printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\n", total+0, common+0, permX+0, permY+0, strictX+0, strictY+0, neither+0
        }' "${RAWMATRIX}" > "${OUT}/.uniq_result_${KEY}.tsv"

    read -r TOT COMMON PERMX PERMY STRICTX STRICTY NEITHER < "${OUT}/.uniq_result_${KEY}.tsv"
    local UNCLASS=$(( TOT - COMMON - STRICTX - STRICTY ))
    local PSX PSY PC PU PPX PPY PN
    PSX=$(awk -v a=$STRICTX -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PSY=$(awk -v a=$STRICTY -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PC=$(awk -v a=$COMMON  -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PU=$(awk -v a=$UNCLASS -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PPX=$(awk -v a=$PERMX  -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PPY=$(awk -v a=$PERMY  -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')
    PN=$(awk -v a=$NEITHER -v b=$TOT 'BEGIN{printf "%.1f",(b>0?100*a/b:0)}')

    UNIQ_DONE_KEY[$KEY]=1
    if command -v md5sum >/dev/null 2>&1; then
        UNIQ_DONE_MD5[$KEY]=$(md5sum "${RAWMATRIX}" | awk '{print $1}')
    fi
    UNIQ_DONE_LABELS[$KEY]="${ARMLABEL}"

    {
        echo "## ${REF} - minlen${ML}"
        echo
        echo "_(genome-wide figure, computed once; shared by: **PLACEHOLDER_LABELS_${KEY}**)_"
        echo
        echo "Total transcripts in matrix (UNFILTERED): ${TOT}"
        echo
        echo "| category | n | % |"
        echo "|---|---|---|"
        echo "| STRICT unique to X_sperm | ${STRICTX} | ${PSX}% |"
        echo "| STRICT unique to Y_sperm | ${STRICTY} | ${PSY}% |"
        echo "| common to both           | ${COMMON} | ${PC}% |"
        echo "| STRICT unclassified      | ${UNCLASS} | ${PU}% |"
        echo "| PERMISSIVE unique to X_sperm | ${PERMX} | ${PPX}% |"
        echo "| PERMISSIVE unique to Y_sperm | ${PERMY} | ${PPY}% |"
        echo "| neither (permissive)     | ${NEITHER} | ${PN}% |"
        echo
        echo "Check: STRICT unique-X + unique-Y + common + unclassified = ${TOT} (of ${TOT})"
        echo "Check: PERMISSIVE unique-X + unique-Y + common + neither  = $(( PERMX + PERMY + COMMON + NEITHER )) (of ${TOT})"
        echo
    } >> "${UNIQ_MD}"
    echo -e "${REF}\t${ML}\t${TOT}\t${STRICTX}\t${STRICTY}\t${COMMON}\t${UNCLASS}\t${PERMX}\t${PERMY}\t${NEITHER}\t${PSX}\t${PSY}\t${PC}\t${PU}\t${PPX}\t${PPY}\t${PN}\tPLACEHOLDER_LABELS_${KEY}" >> "${UNIQ_TSV}"

    echo "[${REF}/min${ML}] unique/common done (genome-wide)"
}

for REF in brahmanY ARSUCD2; do
    if [[ "${REF}" == "brahmanY" ]]; then XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"
    else XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"; fi

    for ARM_TAG in "lncRNA:multi" "lncRNA:mono" "mRNA:multi"; do
        MOL="${ARM_TAG%%:*}"; ARM="${ARM_TAG##*:}"
        for ML in 200 100; do
            if [[ "${ARM}" == "multi" ]]; then
                MATRIX="${RES}/07_DE/${REF}/${MOL}/minlen${ML}/normalized/normalized_counts_${MOL}.tsv"
                if [[ "${MOL}" == "lncRNA" ]]; then
                    CONS_GTF="${RES}/06_codpot/${REF}/minlen${ML}/consensus/lncRNA_consensus.gtf"
                else
                    CONS_GTF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.annotated.gtf"
                fi
            else
                [[ "${MOL}" == "mRNA" ]] && continue
                MATRIX="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/normalized/normalized_counts_lncRNA.tsv"
                CONS_GTF="${RES}/06_codpot_mono/${REF}/minlen${ML}/final/minlen${ML}/consensus/lncRNA_consensus.gtf"
            fi
            RAWMATRIX="$(dirname "${MATRIX}")/raw_counts_all.tsv"
            process_matrix "${REF}" "${ARM}" "${ML}" "${MATRIX}" "${CONS_GTF}" "${XACC}" "${YACC}" "${MOL}"
            register_unique_common "${REF}" "${ML}" "${RAWMATRIX}" "${MOL} ${ARM}-exonic"
        done
    done
done

for KEY in "${!UNIQ_DONE_KEY[@]}"; do
    LABELS="${UNIQ_DONE_LABELS[$KEY]}"
    sed "s|PLACEHOLDER_LABELS_${KEY}|${LABELS}|" "${UNIQ_MD}" > "${UNIQ_MD}.tmp" && mv "${UNIQ_MD}.tmp" "${UNIQ_MD}"
    sed "s|PLACEHOLDER_LABELS_${KEY}|${LABELS}|" "${UNIQ_TSV}" > "${UNIQ_TSV}.tmp" && mv "${UNIQ_TSV}.tmp" "${UNIQ_TSV}"
done
rm -f "${OUT}"/.uniq_result_*.tsv

echo
echo "Gradient report : ${GRAD_MD}"
echo "Unique report   : ${UNIQ_MD}"
echo "Unique TSV      : ${UNIQ_TSV}"
