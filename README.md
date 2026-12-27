# Analysis code: lncRNA and mRNA reanalysis of X-sorted, Y-sorted and unsorted bull spermatozoa

 Warning (December 2026): This code was used on a dataset (PRJNA976949) whose reads probably come mostly from genomic DNA. Check your data for DNA contamination before using this pipeline. A revised version is in preparation.
 
 Code for a reanalysis of public RNA-seq data from X-sorted, Y-sorted and unsorted bull sperm (manuscript in preparation).

> Differentially expressed is not sex-specific: revisiting RNA discovery in X- and Y-sorted bull sperm with two
> reference genomes.

The raw reads are at NCBI (BioProject PRJNA976949; Umar et al. 2025, doi:10.1038/s41598-025-99438-2). The processed
results (assemblies, lncRNA catalogue, DE tables, counts and downstream summaries) are in a separate Zenodo record
(see the article's Data Availability statement).

## Layout

Unpack this archive into an analysis folder and set `PROJECT_DIR` to that folder. All scripts read and write below it:

```
PROJECT_DIR/
  code/
    pipeline/           reads to annotated DE tables (steps 01-07), sample_sheet.tsv, 00_config.sh
    downstream/         analyses of the DE results
    tables/             Table 4 (build_T2_mixture.py), Table 6 (build_T3_enrichment.py), name-based panel (build_T1_panel.py)
    figures/            Figures 1-3 and Supplementary Figure S1
    sequence_matching/  Table 5 (scripts/) and lncRNA agreement between the references (r8/scripts/)
    checks/             X/Y recount (S29), pseudoautosomal check, published genes (S32), CPAT on ARS-UCD2.0, lncRNA pre-filter
  environment/          conda environments
  reference/<REF>/      genome.fa, annotation_stringtie.gtf, HISAT2 index (03a_build_reference.sh)
  results/  qc_report/  tables/  figures/source_data/  logs/      outputs
```

`REF` is `brahmanY` (UOA_Brahman_1, GCF_003369695.1, with the Y chromosome CM011803.1 of UOA_Angus_1,
GCA_003369685.2) or `ARSUCD2` (ARS-UCD2.0, GCF_002263795.3). Every step from alignment on is run for both
references and for two StringTie minimum transcript lengths (`MINLEN` 200 and 100).

Names starting with `r` plus a number (`r6_rarefaction_summary.py`, `r92_concordance_split.R`, `sequence_matching/r8/`)
and the labels R5, R6.3, R7 and R9.2 in some messages and outputs are working labels for Results Sections 3.1 to 3.10
of the article (for example, r8 = Section 3.8 and R9.2 = Section 3.9.2).

## Software

Conda environments (`conda env create -f environment/<name>.yml`):

| Environment | Used for |
|---|---|
| TRANSCRIPT | pipeline, R analyses (R 4.1.3, DESeq2 1.34.0, tximport 1.22.0), CPAT 3.0.5, HISAT2 2.2.2, StringTie 2.2.1, gffcompare 0.12.10, samtools 1.15.1, bedtools 2.30.0 |
| FIGS | figures, sequence matching and the Python checks |
| XREF | minimap2 2.28 |
| pfam_scan_env | transeq (EMBOSS 6.6.0), hmmsearch (HMMER 3.4); BioPerl for FEELnc_classifier |
| cpc2_py3_env, cnci_py2_env, FEELNC | CPC2, CNCI, FEELnc |

Installed in TRANSCRIPT with `Rscript code/pipeline/install_deps.R` (not in the conda file): ashr 2.2.63, gprofiler2 0.2.4.
Installed from their sources under `C_ROOT` (default `PROJECT_DIR`): FEELnc (`FEELnc/`), CNCI (`CNCI/`), CPC2 standalone
1.0.1 (`CPC2_standalone-1.0.1/`) and the Pfam-A database (`pfamdb/`). Versions of every tool are listed in the article.

Settings read from the environment: `PROJECT_DIR` (required), `REF_NAME`, `MINLEN`/`MINLENS`, `CPC2_ENV=cpc2_py3_env`,
`PFAM_ENV=pfam_scan_env`, `CNCI_ENV` (default `cnci_py2_env`). `C_ROOT` can point to a faster disk for the tools and
scratch files. Seeds are fixed at 42 throughout.

## Run order

Commands are run from `PROJECT_DIR` in the TRANSCRIPT environment unless stated otherwise. `P=code/pipeline`,
`D=code/downstream`.

**1. Reads and references**
```
bash $P/setup_project.sh
bash $P/01_download_fastq_qc.sh
bash $P/02_trimming_qc.sh
for REF_NAME in brahmanY ARSUCD2; do
  export REF_NAME
  bash $P/03a_build_reference.sh; bash $P/check_gtf_attrs.sh
  ( source $P/00_config.sh; python3 $P/03_align.py )
  bash $P/check_strandedness_all.sh
  bash $P/04_assembly_stringtie.sh; bash $P/04b_gffcompare.sh          # both lengths in one run
done
```

**2. lncRNA catalogue** (per reference, `MINLENS="200 100"`)
```
bash $P/05_feelnc_prep.sh
( source $P/00_config.sh; for ml in 200 100; do MINLEN=$ml MODE=filter python3 $P/05_feelnc.py; done )
REF_NAME=brahmanY bash $P/05_cpat.sh train; REF_NAME=brahmanY bash $P/05_cpat.sh cutoff     # once
bash $P/05_cpat.sh predict; bash $P/05f_cnci.sh; bash $P/05g_cpc2.sh; bash $P/05h_pfam.sh
bash $P/05i_codpot_consensus.sh                     # multi-exonic arm
bash $P/05_split_mono_multi.sh; bash $P/05k_cascade_mono.sh     # mono-exonic arm (results/mono_arm/<REF>/)
```
The cattle CPAT cutoff from the `cutoff` step was 0.452.

**3. Positional classification (FEELnc_classifier)**, against the annotated mRNAs only, with a fixed Perl hash seed
so that the best partner (`isBest`) is the same on every run (pfam_scan_env, which has BioPerl):
```
source $P/00_config.sh            # REF_NAME set
A=$REF_LOCAL/annotation_mRNA_only.gtf
awk -F'\t' 'NR==FNR { if ($3=="transcript" && $9 ~ /transcript_biotype "mRNA"/) { match($9, /transcript_id "[^"]+"/); k[substr($9,RSTART,RLENGTH)]=1 } next }
            { if (match($9, /transcript_id "[^"]+"/) && (substr($9,RSTART,RLENGTH) in k)) print }' \
    $REF_LOCAL/annotation_stringtie.gtf $REF_LOCAL/annotation_stringtie.gtf > $A
export PERL5LIB=$FEELNC_DIR/lib FEELNCPATH=$FEELNC_DIR PERL_HASH_SEED=42 PERL_PERTURB_KEYS=0
for d in $OUT_ROOT/06_feelnc/$REF_NAME $OUT_ROOT/mono_arm/$REF_NAME/06_feelnc; do for ml in 200 100; do
  c=$d/minlen$ml/comparison
  perl $FEELNC_DIR/scripts/FEELnc_classifier.pl -i $c/lncRNA_intersection.gtf -a $A -l $c/classifier.log \
      > $c/lncRNA_intersection.classifier.txt
done; done
```

**4. Differential expression and annotation** (per reference, after `source $P/00_config.sh`)
```
for ml in 200 100; do
  SET_MODE=mRNA     REF_GTF=$GENOME_GTF MINLEN=$ml Rscript $P/06a_deseq2_sets.R
  SET_MODE=knownlnc REF_GTF=$GENOME_GTF MINLEN=$ml Rscript $P/06a_deseq2_sets.R
  MINLEN=$ml Rscript $P/06b_deseq2_lncRNA.R                                   # multi-exonic lncRNAs
  M=$OUT_ROOT/mono_arm/$REF_NAME
  DE_DIR=$M/07_DE FEELNC_OUT=$M/06_feelnc MINLEN=$ml Rscript $P/06b_deseq2_lncRNA.R   # mono-exonic lncRNAs
done
MINLENS="100 200" Rscript $P/07_annotate_results.R
ln -s $OUT_ROOT/07_DE/$REF_NAME/mRNA $M/07_DE/mRNA
OUT_ROOT=$M DE_DIR=$M/07_DE FEELNC_OUT=$M/06_feelnc MINLENS="100 200" Rscript $P/07_annotate_results.R
```

**5. Downstream analyses** (from `PROJECT_DIR`; enrichment needs internet access to g:Profiler)
```
bash $D/extract_qc_report.sh
bash $D/sample_gradient_and_unique.sh        # also writes the chromosome maps read by the panel and the figures
Rscript $D/derived_tables.R results qc_report/derived
Rscript $D/knownlnc_summary.R results qc_report/knownlnc
bash $D/sexlinked_mrna_enrichment.sh && Rscript $D/sexlinked_mrna_fisher.R
bash $D/chromosome_distribution.sh && bash $D/chromosome_enrichment_test.sh && Rscript $D/chromosome_fisher.R
MAP_MSTRG=1 Rscript $D/mrna_cross_reference_reproducibility.R
bash $D/de_mrna_enrichment.sh; bash $D/autosomal_enrichment.sh
bash $D/cis_gene_join.sh; Rscript $D/cis_enrichment.R; bash $D/lncrna_autosomal_enrichment.sh
bash $D/cis_pair_concordance.sh; bash $D/cis_pair_mechanism.sh
Rscript $D/r92_concordance_split.R qc_report/cis_pair_concordance.tsv qc_report/r92_concordance_split
Rscript $D/lncrna_cisproxy_reproducibility.R
bash $D/proteome_overlap_check.sh; bash $D/proteome_gene_lookup.sh
Rscript $D/go_redundancy_reduce.R
for ct in 1 5 10; do COUNT_THRESHOLD=$ct bash $D/run_rarefaction_check.sh; done
python3 $D/r6_rarefaction_summary.py qc_report/rarefaction_check qc_report/r6_rarefaction_summary.tsv
python3 $D/build_candidate_coordinates.py qc_report/cis_pair_concordance.tsv \
    qc_report/lncrna_cisproxy_reproducibility_summary.tsv qc_report/rarefaction_check qc_report \
    results/05b_gffcompare manuscript/supporting/candidate_lncRNA_coordinates.tsv
for t in T1_panel T2_mixture T3_enrichment; do python3 code/tables/build_$t.py $PROJECT_DIR; done
```
Leave-one-out (library SRR24754570): in `results/09_sensitivity_loo570/`, for each `<REF>_mRNA_minlen<ML>` put
`raw_counts_mRNA_<tag>.tsv` and `Y_vs_X_<tag>.tsv` (copies of the step-4 mRNA outputs) and
`samplesheet_<tag>.tsv` (`(printf 'sample\tcondition\treplicate\n'; grep -v '^#' code/pipeline/sample_sheet.tsv)`), then
run `Rscript ../../code/downstream/loo_v2_mRNAonly.R <REF> <ML>` there, followed by
`bash $D/autosomal_enrichment_LOO.sh` and `Rscript $D/go_redundancy_reduce_LOO.R` from `PROJECT_DIR`.

**6. Figures and Table 5** (FIGS environment)
```
for f in fig1_workflow fig2_dosage fig3_mixture figS1_pca; do python code/figures/$f.py; done
cd code/sequence_matching/scripts
python 01_prepare.py; bash 02_extract_map.sh                 # 02 uses TRANSCRIPT (gffread) and XREF (minimap2)
for w in 0.30-0.75 0.35-0.70 0.40-0.60 0.33-0.83 0.25-1.00 0.10-2.00; do
  python 03_match.py $w; python 05_check_links.py $w; python 04_panel_stats.py $w
done
python 06_sweep_and_table5.py
cd ../r8/scripts
python r8_01_prepare.py; bash r8_02_map.sh; python r8_03_link.py
Rscript r8_04_stats.R; python r8_05_partners.py; python r8_06_details.py       # r8_04 in TRANSCRIPT
```
Table 5 is written by `06_sweep_and_table5.py` to `code/sequence_matching/results/Table5_sequence_matched.tsv`.

**7. Checks** (usage lines at the top of each script)
- `checks/xy_recount/`: X/Y read share per library (Supplementary Table S29).
- `checks/pseudoautosomal/run_all.sh OUT_DIR`: genes on both X and Y, and the sex-linkage tests without them.
- `checks/published_genes/`: published X/Y-differential genes in this dataset (Supplementary Table S32). The gene lists
  are typed in `published_list.py`; `uniprot_map.tsv` (UniProt export) maps the reported protein accessions to genes.
  The Shen et al. (2021, doi:10.1021/acs.jproteome.0c00358) lists are read from that paper's supplementary file
  `pr0c00358_si_003.xlsx`, saved per sheet as TSV in the folder given to `lookup.py`:
  `python3 -c "import pandas as pd; x='pr0c00358_si_003.xlsx'; [pd.read_excel(x, sheet_name=s).to_csv(f'{x}__{s}.tsv', sep='\t', index=False) for s in ('SDEPs 31', 'SEPs 239')]"`
- `checks/cpat_transfer/`: the cattle CPAT model applied to the ARS-UCD2.0 annotation (Methods 2.8.2).
- `checks/prefilter/`: effect of other lncRNA pre-filters on the tested and DE sets (Methods 2.9).

## License

MIT (see LICENSE).
