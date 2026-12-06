# Finalize TCGA objects (GDC renamed `gender` -> `sex_at_birth`; keep extra pan-glioma annotations)
setwd(Sys.getenv("R3_ROOT", unset = getwd()))
suppressPackageStartupMessages(library(dplyr))
x <- readRDS("data/processed/tcga_prepared_raw.rds")
expr_tpm_symbol <- x$expr_tpm_symbol; expr_counts_symbol <- x$expr_counts_symbol; gene_info <- x$gene_info
clinical <- x$clinical
clinical_clean <- clinical %>%
  dplyr::transmute(barcode, patient, project_id, age_at_index, gender = sex_at_birth, sample_type,
    vital_status, days_to_death, days_to_last_follow_up, primary_diagnosis,
    paper_IDH.status, paper_Grade, paper_MGMT.promoter.status, paper_IDH.codel.subtype,
    paper_Telomere.Maintenance, paper_Transcriptome.Subtype,
    paper_ABSOLUTE.purity, paper_Pan.Glioma.DNA.Methylation.Cluster, paper_Supervised.DNA.Methylation.Cluster,
    OS.time = ifelse(vital_status == "Dead", as.numeric(days_to_death), as.numeric(days_to_last_follow_up)),
    OS = ifelse(vital_status == "Dead", 1, 0),
    IDH_status = paper_IDH.status, Grade = paper_Grade, MGMT_status = paper_MGMT.promoter.status,
    Subtype = paper_Transcriptome.Subtype)
clinical_valid <- clinical_clean %>% dplyr::filter(!is.na(OS.time) & OS.time > 0)
cat(sprintf("expr %d x %d; clinical_valid %d rows, %d patients\n", nrow(expr_tpm_symbol), ncol(expr_tpm_symbol),
            nrow(clinical_valid), length(unique(clinical_valid$patient))))
save(expr_tpm_symbol, expr_counts_symbol, clinical_clean, clinical_valid, gene_info,
     file = "data/processed/tcga_glioma_expression.RData")
