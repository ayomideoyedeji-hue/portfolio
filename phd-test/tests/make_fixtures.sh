#!/bin/sh
# Generates small synthetic data files that imitate the real TCGA-GBM layout,
# including the quirks the parser has to survive:
#   * multi-line biotab headers (display names + CDE ID rows)
#   * several samples belonging to the same patient
#   * 1:n patient-to-row relations (two drug rows for one patient)
#   * [Not Available] / [Unknown] placeholders
#   * a column that appears in more than one clinical file
#   * a patient with RNA-seq but no clinical record, and vice versa
#   * CRLF line endings and empty trailing cells
set -e
dir="${1:?usage: make_fixtures.sh OUTDIR}"
mkdir -p "$dir"
t=$(printf '\t')

# ---- expression matrix: only the header line matters to the program --------
{
  printf 'gene_id%s"TCGA-02-0001-01A-01R-1849-01"%s"TCGA-28-2513-01A-01R-1850-01"' "$t" "$t"
  printf '%s"TCGA-28-2513-11A-01R-1850-01"%s"TCGA-19-1389-01A-01R-1850-01"' "$t" "$t"
  printf '%s"TCGA-06-0125-01A-01R-1849-01"%s"TCGA-99-9999-01A-01R-1850-01"\n' "$t" "$t"
  printf 'ENSG00000000003%s12.4%s0.0%s3.1%s8.8%s1.2%s0.4\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'ENSG00000000005%s0.0%s1.7%s0.2%s0.0%s5.5%s2.2\n' "$t" "$t" "$t" "$t" "$t" "$t"
} > "$dir/GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt"

# ---- clinical_patient: three header lines, then data ----------------------
{
  printf 'bcr_patient_uuid%sbcr_patient_barcode%sprimary_therapy_outcome_success%sperson_neoplasm_cancer_status%sage_at_initial_pathologic_diagnosis%stumor_tissue_site%sradiation_therapy\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'Patient UUID%sTCGA Barcode%sPrimary Therapy Outcome%sCancer Status%sAge at Diagnosis%sTumour Site%sRadiation Therapy\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'CDE_ID:%sCDE_ID:2673794%sCDE_ID:3104721%sCDE_ID:2879118%sCDE_ID:2006657%sCDE_ID:3427536%sCDE_ID:268181\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'uuid-1%sTCGA-02-0001%sProgressive Disease%sWITH TUMOR%s67%sBrain%sYES\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'uuid-2%sTCGA-28-2513%sStable Disease%sTUMOR FREE%s82%sBrain%sYES\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'uuid-3%sTCGA-19-1389%s[Not Available]%sWITH TUMOR%s71%sBrain%sNO\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'uuid-4%sTCGA-06-0125%sComplete Response%sTUMOR FREE%s55%sBrain%sYES\n' "$t" "$t" "$t" "$t" "$t" "$t"
  printf 'uuid-5%sTCGA-76-4925%sPartial Response%sWITH TUMOR%s60%sBrain%sYES\n' "$t" "$t" "$t" "$t" "$t" "$t"
} > "$dir/clinical_patient_GBM.txt"

# ---- clinical_followup: CRLF endings, overlapping columns, empty cells ----
{
  printf 'bcr_patient_uuid%sbcr_patient_barcode%snew_tumor_events%sperson_neoplasm_cancer_status%sradiation_therapy\r\n' "$t" "$t" "$t" "$t"
  printf 'Patient UUID%sTCGA Barcode%sNew Tumour Events%sCancer Status%sRadiation Therapy\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-1%sTCGA-02-0001%sYES%sWITH TUMOR%sYES\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-1%sTCGA-02-0001%sYES%s[Unknown]%s\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-2%sTCGA-28-2513%sNO%sTUMOR FREE%sYES\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-3%sTCGA-19-1389%sYES%sWITH TUMOR%sNO\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-4%sTCGA-06-0125%s[Not Available]%sTUMOR FREE%sYES\r\n' "$t" "$t" "$t" "$t"
  printf 'uuid-5%sTCGA-76-4925%sYES%sWITH TUMOR%sYES\r\n' "$t" "$t" "$t" "$t"
} > "$dir/clinical_followup_GBM.txt"

# ---- clinical_drug: 1:n, one patient has two treatments ------------------
{
  printf 'bcr_patient_uuid%sbcr_patient_barcode%sdrug_name%stherapy_types%sroute_of_administrations\n' "$t" "$t" "$t" "$t"
  printf 'Patient UUID%sTCGA Barcode%sDrug Name%sTherapy Type%sRoute\n' "$t" "$t" "$t" "$t"
  printf 'CDE_ID:%sCDE_ID:2673794%sCDE_ID:2975232%sCDE_ID:2793508%sCDE_ID:2792300\n' "$t" "$t" "$t" "$t"
  printf 'uuid-1%sTCGA-02-0001%sTemozolomide%sChemotherapy%sORAL\n' "$t" "$t" "$t" "$t"
  printf 'uuid-2%sTCGA-28-2513%sTemozolomide%sChemotherapy%sORAL\n' "$t" "$t" "$t" "$t"
  printf 'uuid-2%sTCGA-28-2513%sBevacizumab%sTargeted Molecular therapy%sINTRAVENOUS\n' "$t" "$t" "$t" "$t"
  printf 'uuid-3%sTCGA-19-1389%sTemozolomide%sChemotherapy%sORAL\n' "$t" "$t" "$t" "$t"
  printf 'uuid-5%sTCGA-76-4925%sTemozolomide%sChemotherapy%sORAL\n' "$t" "$t" "$t" "$t"
} > "$dir/clinical_drug_GBM.txt"

# ---------------------------------------------------------------------------
# Second fixture set: the R write.csv dialect the real GBM files actually use.
# Comma separated, every field quoted, an unnamed leading row-name column (so
# data rows have one field more than the header), NA for missing values, a
# value containing a comma, and bcr_patient_barcode as the LAST column of the
# follow-up table rather than the first.
# ---------------------------------------------------------------------------
mkdir -p "$dir/csv"

cat > "$dir/csv/GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt" <<'EOF'
"","TCGA-02-0001-01A-01R-1849-01","TCGA-28-2513-01A-01R-1850-01","TCGA-28-2513-11A-01R-1850-01","TCGA-19-1389-01A-01R-1850-01","TCGA-06-0125-01A-01R-1849-01","TCGA-99-9999-01A-01R-1850-01"
"ENSG00000000003",12.4,0.0,3.1,8.8,1.2,0.4
EOF

cat > "$dir/csv/clinical_patient_GBM.txt" <<'EOF'
"bcr_patient_barcode","primary_therapy_outcome_success","person_neoplasm_cancer_status","age_at_initial_pathologic_diagnosis","tumor_tissue_site","radiation_therapy"
"1","TCGA-02-0001","Progressive Disease","WITH TUMOR",67,"Brain","YES"
"2","TCGA-28-2513","Stable Disease","TUMOR FREE",82,"Brain","YES"
"3","TCGA-19-1389",NA,"WITH TUMOR",71,"Brain","NO"
"4","TCGA-06-0125","Complete Response","TUMOR FREE",55,"Brain","YES"
"5","TCGA-76-4925","Partial Response","WITH TUMOR",60,"Brain","YES"
EOF

cat > "$dir/csv/clinical_followup_GBM.txt" <<'EOF'
"new_tumor_events","person_neoplasm_cancer_status","radiation_therapy","bcr_patient_barcode"
"1","Recurrence, locoregional","WITH TUMOR","YES","TCGA-02-0001"
"2","Recurrence, locoregional",NA,"","TCGA-02-0001"
"3","NO","TUMOR FREE","YES","TCGA-28-2513"
"4","YES","WITH TUMOR","NO","TCGA-19-1389"
"5",NA,"TUMOR FREE","YES","TCGA-06-0125"
"6","YES","WITH TUMOR","YES","TCGA-76-4925"
EOF

cat > "$dir/csv/clinical_drug_GBM.txt" <<'EOF'
"bcr_patient_barcode","drug_name","therapy_types","route_of_administrations"
"1","TCGA-02-0001","Temozolomide","Chemotherapy","ORAL"
"2","TCGA-28-2513","Temozolomide","Chemotherapy","ORAL"
"3","TCGA-28-2513","Bevacizumab","Targeted Molecular therapy","INTRAVENOUS"
"4","TCGA-19-1389","Temozolomide","Chemotherapy","ORAL"
"5","TCGA-76-4925","Temozolomide","Chemotherapy","ORAL"
EOF
