#!/usr/bin/env bash
# run_cpat_transfer.sh - scores the ARS-UCD2.0 annotated mRNAs (5,000-transcript sample) and lncRNAs, and the
# brahmanY training sequences, with the cattle CPAT model and the settings of 05_cpat.sh.

set -uo pipefail
D=${PROJECT_DIR:?}/cpat_transfer_check
M=${PROJECT_DIR:?}/cpat_model_cattle
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate TRANSCRIPT 2>/dev/null; set -u
[[ "$(cpat --version 2>&1)" == "cpat 3.0.5" ]] || { echo "wrong CPAT: $(cpat --version 2>&1)"; exit 1; }
clean_fa () {
    awk 'BEGIN{RS=">"; ORS=""} NR>1 { hdr=$0; sub(/\n.*/,"",hdr); sub(/[ \t].*/,"",hdr);
         seq=$0; sub(/^[^\n]*\n/,"",seq); gsub(/[\n\r]/,"",seq);
         if (hdr != "" && seq ~ /[ACGTacgt]/) print ">"hdr"\n"seq"\n"; }' "$1" > "$2"; }
clean_fa ${PROJECT_DIR:?}/reference_local/ARSUCD2/annotation_mRNA_sample5k.fa "$D/inputs/ARSUCD2_mRNA.fa"
clean_fa ${PROJECT_DIR:?}/reference_local/ARSUCD2/annotation_lncRNA_only.fa   "$D/inputs/ARSUCD2_lncRNA.fa"
cp "$M/cattle_mrna.clean.fa" "$D/inputs/brahmanY_mRNA_training.fa"
cp "$M/cattle_lnc.clean.fa"  "$D/inputs/brahmanY_lncRNA_training.fa"
cd "$D/out"
for s in ARSUCD2_mRNA ARSUCD2_lncRNA brahmanY_mRNA_training brahmanY_lncRNA_training; do
    echo "[$(date '+%F %T')] $s: $(grep -c '^>' "$D/inputs/$s.fa") sequences"
    cpat -x "$M/cattle_Hexamer.tsv" -d "$M/cattle.logit.RData" -g "$D/inputs/$s.fa" \
         --antisense --top-orf=5 --min-orf=75 --best-orf=p \
         --log-file="$D/logs/$s.cpat.log" -o "$D/out/$s" > "$D/logs/$s.stdout" 2>&1 \
        || { echo "cpat failed for $s"; exit 1; }
done
echo "[$(date '+%F %T')] all done"
