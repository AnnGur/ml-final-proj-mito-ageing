#!/usr/bin/env bash
# Download all public data for the project.
# Run from the project root in your own Terminal:   bash scripts/download_data.sh
# Total size: roughly 1-1.5 GB (GTEx per-tissue TPM files are the bulk).
# Safe to re-run: files that already exist are skipped, partial downloads resume.

set -euo pipefail
cd "$(dirname "$0")/.."

GTEX_DIR=data/raw/gtex
MITO_DIR=data/raw/mitocarta
MOTR_DIR=data/raw/motrpac
mkdir -p "$GTEX_DIR" "$MITO_DIR" "$MOTR_DIR"

fetch () {  # fetch URL DEST
  local url="$1" dest="$2"
  if [[ -s "$dest" ]]; then
    echo "  exists: $dest"
  else
    echo "  downloading: $(basename "$dest")"
    if ! curl -fL --retry 3 -C - -o "$dest.part" "$url"; then
      echo "  FAILED: $url" >&2
      rm -f "$dest.part"
      return 1
    fi
    mv "$dest.part" "$dest"
  fi
}

echo "== GTEx v8 annotations (open access) =="
GTEX_ANN=https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files
fetch "$GTEX_ANN/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"  "$GTEX_DIR/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
fetch "$GTEX_ANN/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" "$GTEX_DIR/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"

echo "== GTEx v8 gene TPM, per tissue =="
# Keep this list in sync with TISSUES in src/mitoage/config.py
TISSUES=(
  muscle_skeletal
  heart_left_ventricle
  artery_tibial
  adipose_subcutaneous
  liver
  lung
  skin_sun_exposed_lower_leg
)
GTEX_TPM=https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/tpms-by-tissue
failed=()
for t in "${TISSUES[@]}"; do
  fetch "$GTEX_TPM/gene_tpm_2017-06-05_v8_${t}.gct.gz" "$GTEX_DIR/gene_tpm_v8_${t}.gct.gz" || failed+=("$t")
done

echo "== MitoCarta3.0 =="
MITO=https://personal.broadinstitute.org/scalvo/MitoCarta3.0
fetch "$MITO/Human.MitoPathways3.0.gmx" "$MITO_DIR/Human.MitoPathways3.0.gmx"
fetch "$MITO/Human.MitoCarta3.0.xls"    "$MITO_DIR/Human.MitoCarta3.0.xls"

echo "== MoTrPAC transcriptomics differential analysis (Zenodo 10.5281/zenodo.8382114) =="
fetch "https://zenodo.org/records/8382114/files/TRNSCRPT_timeweise_dea.RData?download=1" "$MOTR_DIR/TRNSCRPT_timeweise_dea.RData"

echo "== MoTrPAC standard transcriptomics results + rat->human gene map (GitHub data package) =="
# The Zenodo file above is adjusted for mitochondrial content (covariates mt_reads / cardiolipin).
# These are the main-paper (unadjusted) results, used as the primary exercise comparison.
STD_DIR="$MOTR_DIR/standard_da"; mkdir -p "$STD_DIR"
GH_RAW=https://raw.githubusercontent.com/MoTrPAC/MotrpacRatTraining6moData/main/data
GH_LFS=https://media.githubusercontent.com/media/MoTrPAC/MotrpacRatTraining6moData/main/data
gh_fetch () {  # gh_fetch OBJECT
  local f="$STD_DIR/$1.rda"
  fetch "$GH_RAW/$1.rda" "$f" || return 1
  if head -c 40 "$f" | grep -q "git-lfs"; then   # pointer file -> fetch real file from LFS
    rm -f "$f"; fetch "$GH_LFS/$1.rda" "$f" || return 1
  fi
}
motr_failed=()
for obj in RAT_TO_HUMAN_GENE TRNSCRPT_SKMGN_DA TRNSCRPT_HEART_DA TRNSCRPT_LIVER_DA TRNSCRPT_WATSC_DA TRNSCRPT_LUNG_DA TRNSCRPT_KIDNEY_DA; do
  gh_fetch "$obj" || motr_failed+=("$obj")
done
if (( ${#motr_failed[@]} )); then
  echo "MoTrPAC GitHub objects not downloaded: ${motr_failed[*]}"
  echo "Fallback (needs R):  Rscript scripts/download_motrpac_standard_da.R"
fi

echo "== Human skeletal-muscle exercise data (notebook 05) =="
HX_DIR=data/raw/human_exercise; mkdir -p "$HX_DIR/gse97084" "$HX_DIR/metamex"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084
fetch "$GEO/suppl/GSE97084_GeneCount_raw.tsv.gz"   "$HX_DIR/gse97084/GSE97084_GeneCount_raw.tsv.gz"
fetch "$GEO/suppl/GSE97084_GeneCount_raw_2.tsv.gz" "$HX_DIR/gse97084/GSE97084_GeneCount_raw_2.tsv.gz"
fetch "$GEO/soft/GSE97084_family.soft.gz"          "$HX_DIR/gse97084/GSE97084_family.soft.gz"
MMX=https://raw.githubusercontent.com/NicoPillon/MetaMEx/main/data/merged_stats
for k in training_aerobic training_resistance training_hit training_combined inactivity; do
  fetch "$MMX/stats_human_$k.feather" "$HX_DIR/metamex/stats_human_$k.feather"
done
echo "Then run (needs R + DESeq2):  Rscript scripts/gse97084_deseq2.R"

echo "== MoTrPAC per-animal muscle RNA-seq + phenotypes (notebook 18) =="
PA=data/raw/motrpac/per_animal; mkdir -p "$PA"
for obj in TRNSCRPT_SKMGN_NORM_DATA TRNSCRPT_SKMVL_NORM_DATA PHENO TRNSCRPT_META; do
  fetch "$GH_RAW/$obj.rda" "$PA/$obj.rda" || true
  if [[ -s "$PA/$obj.rda" ]] && head -c 40 "$PA/$obj.rda" | grep -q "git-lfs"; then rm -f "$PA/$obj.rda"; fetch "$GH_LFS/$obj.rda" "$PA/$obj.rda"; fi
done

echo "== Interventions: MASTERS (GSE157585) and nicotinamide riboside (GSE133261), notebook 16 =="
mkdir -p data/raw/interventions/gse157585 data/raw/interventions/gse133261
G1=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157585
fetch "$G1/suppl/GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz" "data/raw/interventions/gse157585/GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz"
fetch "$G1/soft/GSE157585_family.soft.gz" "data/raw/interventions/gse157585/GSE157585_family.soft.gz"
G2=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133261
fetch "$G2/suppl/GSE133261_Lavery_Normalised_counts_Deseq2.txt.gz" "data/raw/interventions/gse133261/GSE133261_Lavery_Normalised_counts_Deseq2.txt.gz"
fetch "$G2/soft/GSE133261_family.soft.gz" "data/raw/interventions/gse133261/GSE133261_family.soft.gz"

# GEO sample records as plain SOFT text (the FTP soft/ folder sometimes refuses scripted downloads)
geo_samples() { fetch "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$1&targ=gsm&form=text&view=brief" "$2/samples.txt"; }

echo "== Sarcopenia cohorts (notebooks 19-20) =="
for pair in GSE111016:sss GSE111010:jss GSE111006:hss; do
  g=${pair%%:*}; c=${pair##*:}; d=data/raw/sarcopenia/$g; mkdir -p "$d"
  fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/$g/suppl/${g}_allSamplesCounts_htseqcov1_${c}_forGEO.csv.gz" "$d/${g}_allSamplesCounts_htseqcov1_${c}_forGEO.csv.gz"
  geo_samples "$g" "$d"
done
d=data/raw/sarcopenia/GSE167186; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/suppl/GSE167186_counts.csv.gz" "$d/GSE167186_counts.csv.gz"
geo_samples GSE167186 "$d"

echo "== Bed rest (notebook 21) =="
d=data/raw/inactivity/GSE113165; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113165/suppl/GSE113165_counts.txt.gz" "$d/GSE113165_counts.txt.gz"
geo_samples GSE113165 "$d"
d=data/raw/inactivity/GSE186045; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186045/suppl/GSE186045_tpm_table.xlsx" "$d/GSE186045_tpm_table.xlsx"
geo_samples GSE186045 "$d"

echo "== Long-term training and immobilisation, Affymetrix arrays (notebook 23) =="
d=data/raw/longterm/GSE9103; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE9nnn/GSE9103/matrix/GSE9103_series_matrix.txt.gz" "$d/GSE9103_series_matrix.txt.gz"
geo_samples GSE9103 "$d"
d=data/raw/inactivity/GSE14901; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14901/matrix/GSE14901_series_matrix.txt.gz" "$d/GSE14901_series_matrix.txt.gz"
geo_samples GSE14901 "$d"
d=data/raw/external/gpl570; mkdir -p "$d"
if [[ ! -s "$d/GPL570.txt.gz" ]]; then   # probe -> gene symbol table of the HG-U133 Plus 2 array
  fetch "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=data" "$d/GPL570.txt"
  gzip "$d/GPL570.txt"
fi

echo "== Pre-registered prospective test, GSE28422 (notebook 30) =="
d=data/raw/prospective/GSE28422; mkdir -p "$d"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28422/matrix/GSE28422_series_matrix.txt.gz" "$d/GSE28422_series_matrix.txt.gz"
geo_samples GSE28422 "$d"

echo "== Screen of unseen public muscle studies, 12 GEO series (notebook 31; about 30 MB) =="
S=data/raw/screen
for pair in GSE224900:GSE224900_19565R_counts.txt.gz GSE224900:GSE224900_20063R_counts.txt.gz \
            GSE211204:GSE211204_RawCountFile_RSEM_genes.txt.gz GSE310858:GSE310858_Read_counts.txt.gz \
            GSE157988:GSE157988_NMN_all.gene_counts.xlsx GSE282733:GSE282733_SAMS2_count_table.txt.gz \
            GSE283368:GSE283368_raw_count_matrix.txt.gz GSE312780:GSE312780_salmon.merged.gene_counts.tsv.gz \
            GSE309217:GSE309217_Raw_counts.txt.gz GSE271452:GSE271452_TxImport.GeneLevel.counts.GEO.tar.gz \
            GSE271606:GSE271606_Read_counts_EMS.txt.gz GSE226646:GSE226646_raw_counts.csv.gz \
            GSE144304:GSE144304_JoinedCounts.txt.gz; do
  g=${pair%%:*}; f=${pair##*:}; n=${g:0:${#g}-3}nnn; mkdir -p "$S/$g"
  fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/$n/$g/suppl/$f" "$S/$g/$f"
  fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/$n/$g/matrix/${g}_series_matrix.txt.gz" "$S/$g/${g}_series_matrix.txt.gz"
done
mkdir -p "$S/GSE271452/x" && tar -xzf "$S/GSE271452/GSE271452_TxImport.GeneLevel.counts.GEO.tar.gz" -C "$S/GSE271452/x"

echo "== Main single-nucleus reference: human skeletal muscle ageing atlas (notebook 24; 2 GB) =="
d=data/raw/external/muscle_ageing_atlas; mkdir -p "$d"
fetch "https://cellgeni.cog.sanger.ac.uk/muscleageingcellatlas/SKM_human_pp_cells2nuclei_2023-06-22.h5ad" "$d/SKM_human_pp_cells2nuclei_2023-06-22.h5ad"

echo "== Check single-nucleus reference, GSE167186 (notebook 24; the 17 donors' 10x matrices, ~120 MB) =="
d=data/raw/sarcopenia/GSE167186/snrna; mkdir -p "$d"
curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/suppl/filelist.txt | awk '/\.h5/{print $2}' | while read -r f; do
  gsm=${f%%_*}
  fetch "https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$d/$f"
done

echo "== Second external muscle cohort, GSE164471 / GESTALT (notebook 08) =="
mkdir -p data/raw/external/gse164471
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz" \
      "data/raw/external/gse164471/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"

echo "== Alcohol-related liver disease cohorts, GSE142530 / GSE167308 / GSE28619 (notebook 26) =="
G=https://ftp.ncbi.nlm.nih.gov/geo
A=data/raw/external/alcohol
mkdir -p $A/GSE142530 $A/GSE167308 $A/GSE28619
fetch "$G/series/GSE142nnn/GSE142530/suppl/GSE142530_Annoted-RNAseq-with-SampleIDs.csv.gz" "$A/GSE142530/counts.csv.gz"
fetch "$G/series/GSE142nnn/GSE142530/matrix/GSE142530_series_matrix.txt.gz" "$A/GSE142530/series_matrix.txt.gz"
fetch "$G/series/GSE167nnn/GSE167308/suppl/GSE167308_S19104_rawcount.tsv.gz" "$A/GSE167308/counts.tsv.gz"
fetch "$G/series/GSE167nnn/GSE167308/matrix/GSE167308_series_matrix.txt.gz" "$A/GSE167308/series_matrix.txt.gz"
fetch "$G/series/GSE28nnn/GSE28619/matrix/GSE28619_series_matrix.txt.gz" "$A/GSE28619/series_matrix.txt.gz"
# GPL570 probe annotation (about 80 MB text export)
fetch "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=data" "$A/GSE28619/GPL570.txt"

echo "== GWAS summary statistics for the alcohol -> mtDNA copy number MR (notebook 27; streams about 670 MB, keeps about 0.6 MB) =="
.venv/bin/python -I scripts/fetch_mr_data.py

echo "== GWAS summary statistics for the physical activity -> mtDNA copy number MR (notebook 28; streams about 3 GB, keeps about 2 MB) =="
.venv/bin/python -I scripts/fetch_mr_activity.py

echo
if (( ${#failed[@]} )); then
  echo "Some GTEx tissues failed: ${failed[*]}"
  echo "Check the exact file names at https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression"
  exit 1
fi
echo "All downloads finished."
du -sh data/raw/*
