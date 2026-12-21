# Script 01: EBV DNA group reanalysis (DESeq2 models, sensitivity analyses, deconvolution).

# Standalone relative path resolution (optional BASE_DIR and R_LIBS_USER env vars)
args_cli <- commandArgs(trailingOnly = TRUE)
base_out <- if (length(args_cli) >= 1 && nzchar(args_cli[1])) args_cli[1] else Sys.getenv("BASE_DIR", unset = ".")
base_out <- normalizePath(base_out, mustWork = TRUE)
extra_lib <- Sys.getenv("R_LIBS_USER", unset = "")
if (nzchar(extra_lib)) .libPaths(c(strsplit(extra_lib, .Platform$path.sep)[[1]], .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(pROC)
  library(car)
})

in_dir  <- file.path(base_out, "inputs")
tab_dir <- file.path(base_out, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Expected input files inside ./inputs/ (source data are described in Methods)
rcc_tar    <- file.path(in_dir, "GSE224450_RAW.tar")
geo_mat_gz <- file.path(in_dir, "GSE224450_series_matrix.txt.gz")
tech_csv   <- file.path(in_dir, "GSE224450_technical_metadata.csv")
cib_csv    <- file.path(in_dir, "cibersort_results.csv")
est_csv    <- file.path(in_dir, "immune_estimate_scores.csv")
mcp_csv    <- file.path(in_dir, "immune_mcpcounter_scores.csv")
epic_csv   <- file.path(in_dir, "immune_epic_scores.csv")
quant_csv  <- file.path(in_dir, "immune_quantiseq_scores.csv")
lm22_local <- file.path(in_dir, "LM22.txt")

# Explicit legacy 22-sample cohort identifiers copied verbatim from archived original pipeline:
#   nanostring_raw_rcc_full_pipeline/R/01_data.R lines 6-14.
# Note: GSM7024424 has no numeric EBV DNA, AJCC stage, or metastasis status in GEO; its legacy
# inclusion in Low_CP is unverifiable from public records and it is EXCLUDED from primary n=21.
legacy_low_ids <- c("GSM7024418", "GSM7024402", "GSM7024424", "GSM7024411", "GSM7024416")
legacy_high_ids <- c(
  "GSM7024387", "GSM7024389", "GSM7024391", "GSM7024392", "GSM7024394",
  "GSM7024396", "GSM7024398", "GSM7024404", "GSM7024407", "GSM7024413",
  "GSM7024414", "GSM7024422", "GSM7024385", "GSM7024400", "GSM7024420",
  "GSM7024409", "GSM7024405"
)
pretreat_ids <- c(legacy_low_ids, legacy_high_ids)

headline_up <- c("CCL21", "SPIB", "MS4A1", "VCAM1", "FASLG", "CCL19", "CXCL9", "CD247", "CD3D", "PTEN", "BCL2", "GZMA", "C7")
headline_dn <- c("SLC11A1", "S100A12", "CSF3R", "CXCL8", "S100A8", "S100A9", "TREM1", "IL1B", "IL17A", "CXCL2", "IL6")
headline_genes <- c(headline_up, headline_dn)

# ------------------------------------------------------------------------------
# 1. Parse GEO series matrix for BOR, Trial ID, WHO stage, smoking, etc.
# ------------------------------------------------------------------------------
cat("[1/8] Parsing GEO series matrix & building complete Table S9 manifest...\n")
con <- gzfile(geo_mat_gz, "rt")
geo_lines <- readLines(con)
close(con)

parse_geo_row <- function(line) {
  parts <- strsplit(line, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", parts)
}

accs   <- parse_geo_row(geo_lines[grep("^!Sample_geo_accession\t", geo_lines)[1]])
titles <- parse_geo_row(geo_lines[grep("^!Sample_title\t", geo_lines)[1]])
char_idx <- grep("^!Sample_characteristics_ch1\t", geo_lines)

age_vec <- rep(NA_real_, length(accs))
sex_vec <- rep(NA_character_, length(accs))
stg_vec <- rep(NA_character_, length(accs))
met_vec <- rep(NA_character_, length(accs))
ebv_vec <- rep(NA_character_, length(accs))
bor_vec <- rep(NA_character_, length(accs))
who_vec <- rep(NA_character_, length(accs))
smk_vec <- rep(NA_character_, length(accs))
for (ci in char_idx) {
  vals <- parse_geo_row(geo_lines[ci])
  for (j in seq_along(vals)) {
    v <- vals[j]
    val_clean <- trimws(sub("^[^:]+:", "", v))
    if (val_clean == "NA" || !nzchar(val_clean)) val_clean <- NA_character_
    if (grepl("^age:", v, ignore.case = TRUE)) age_vec[j] <- suppressWarnings(as.numeric(val_clean))
    if (grepl("^sex:", v, ignore.case = TRUE)) sex_vec[j] <- val_clean
    if (grepl("^staging \\(ajcc\\):", v, ignore.case = TRUE)) stg_vec[j] <- val_clean
    if (grepl("^metastasis\\?:", v, ignore.case = TRUE)) met_vec[j] <- val_clean
    if (grepl("^baseline ebv dna", v, ignore.case = TRUE)) ebv_vec[j] <- val_clean
    if (grepl("^best overall response:", v, ignore.case = TRUE)) bor_vec[j] <- val_clean
    if (grepl("^staging \\(who\\):", v, ignore.case = TRUE)) who_vec[j] <- val_clean
    if (grepl("^smoking status:", v, ignore.case = TRUE)) smk_vec[j] <- val_clean
  }
}
geo_df <- data.frame(
  sample = accs,
  Trial_ID = titles,
  age = age_vec,
  sex = sex_vec,
  stage = stg_vec,
  metastasis = met_vec,
  ebv_dna_record = ebv_vec,
  BOR = bor_vec,
  WHO_Type = who_vec,
  Smoking = smk_vec,
  stringsAsFactors = FALSE
)

# Restrict strictly to the 22 pretreatment biopsies and derive censoring / numeric bounds directly from GEO
clin <- geo_df[match(pretreat_ids, geo_df$sample), , drop = FALSE]
stopifnot(nrow(clin) == 22, !any(is.na(clin$sample)))
clin$group <- ifelse(clin$sample %in% legacy_low_ids, "Low_CP", "High_CP")
clin$stage4c <- ifelse(is.na(clin$stage), NA_character_, ifelse(clin$stage == "4C", "Stage4C", "OtherStage"))
clin$ebv_censored <- ifelse(
  is.na(clin$ebv_dna_record), "missing",
  ifelse(grepl("^<", clin$ebv_dna_record), "left",
         ifelse(grepl("^>", clin$ebv_dna_record), "right", "exact"))
)
clin$ebv_num <- suppressWarnings(as.numeric(clin$ebv_dna_record))
clin$ebv_bound <- ifelse(
  clin$ebv_censored == "missing", NA_real_,
  ifelse(clin$ebv_censored == "left", as.numeric(gsub("[^0-9.]", "", clin$ebv_dna_record)),
         ifelse(clin$ebv_censored == "right", as.numeric(gsub("[^0-9.]", "", clin$ebv_dna_record)),
                clin$ebv_num))
)
clin$ebv_half <- ifelse(
  clin$ebv_censored == "missing", NA_real_,
  ifelse(clin$ebv_censored == "left", clin$ebv_bound / 2, clin$ebv_bound)
)
clin$log10_ebv_bound <- log10(clin$ebv_bound)
clin$log10_ebv_half <- log10(clin$ebv_half)
write.csv(clin, file.path(tab_dir, "clinical_parsed_from_geo.csv"), row.names = FALSE)

tech <- read.csv(tech_csv, stringsAsFactors = FALSE)
est_raw <- read.csv(est_csv, check.names = FALSE, stringsAsFactors = FALSE)
rownames(est_raw) <- est_raw$cell_type
est_t <- as.data.frame(t(est_raw[, -1]))
est_t$sample <- rownames(est_t)
colnames(est_t) <- c("ESTIMATE_StromaScore", "ESTIMATE_ImmuneScore", "ESTIMATE_Score", "ESTIMATE_Purity", "sample")

cib_raw <- read.csv(cib_csv, row.names = 1, check.names = FALSE)
cib_qc <- data.frame(
  sample = rownames(cib_raw),
  CIBERSORT_P = cib_raw$`P-value`,
  CIBERSORT_Corr = cib_raw$Correlation,
  CIBERSORT_RMSE = cib_raw$RMSE,
  stringsAsFactors = FALSE
)

manifest <- merge(clin, tech[, c("accession", "Date", "CartridgeID", "BindingDensity", "FovCount", "FovCounted")],
                  by.x = "sample", by.y = "accession", all.x = TRUE)
manifest <- merge(manifest, est_t, by = "sample", all.x = TRUE)
manifest <- merge(manifest, cib_qc, by = "sample", all.x = TRUE)

# Explicit exposure definitions (primary = continuous log10 EBV DNA in n=21 numeric samples;
# 7,800 copies/mL = uncalibrated numerical threshold sensitivity, NOT equivalent to Lim et al. 7,800 IU/mL;
# ~1,500 copies/mL = post hoc gap split inside 1,045-1,995 copies/mL)
manifest$Primary_n21_Included <- manifest$ebv_censored != "missing"
manifest$Group_1500 <- ifelse(
  !manifest$Primary_n21_Included, "Unclassified",
  ifelse(manifest$ebv_bound <= 1500, "Low_CP", "High_CP")
)
manifest$Group_7800 <- ifelse(
  !manifest$Primary_n21_Included, "Unclassified",
  ifelse(manifest$ebv_bound < 7800, "EBV_low_7800", "EBV_high_7800")
)
manifest$Legacy_Group_n22 <- manifest$group
stage_map <- c("2" = 1, "3" = 2, "4A" = 3, "4B" = 4, "4C" = 5)
manifest$Stage_Ordinal <- unname(stage_map[as.character(manifest$stage)])
manifest$AJCC_Stage <- ifelse(is.na(manifest$stage), "Unspecified", paste0("Stage ", manifest$stage))
manifest$BOR_Binary <- ifelse(manifest$BOR == "PR", "PR", "SD_PD")
manifest$CIBERSORT_Fit_Pass <- (manifest$CIBERSORT_Corr >= 0.30) & (manifest$CIBERSORT_RMSE <= 1.0)
manifest <- manifest[order(manifest$sample), ]

# Export clean Table S9 manifest
s9_out <- data.frame(
  GEO_Accession = manifest$sample,
  Trial_ID = manifest$Trial_ID,
  Baseline_EBV_DNA_copies_mL = ifelse(is.na(manifest$ebv_dna_record), "Missing (NA)", manifest$ebv_dna_record),
  EBV_Censor_Status = manifest$ebv_censored,
  Group_1500_Exploratory = manifest$Group_1500,
  Group_7800_NumSens = manifest$Group_7800,
  Legacy_n22_Script_Group = manifest$Legacy_Group_n22,
  Primary_n21_Included = ifelse(manifest$Primary_n21_Included, "Included", "Excluded"),
  Age_y = manifest$age,
  Sex = manifest$sex,
  AJCC_Stage = manifest$AJCC_Stage,
  Stage_Ordinal = ifelse(is.na(manifest$Stage_Ordinal), "", manifest$Stage_Ordinal),
  Distant_Metastasis = ifelse(is.na(manifest$metastasis), "Unspecified", manifest$metastasis),
  Best_Overall_Response = manifest$BOR,
  CartridgeID = manifest$CartridgeID,
  Scan_Date = manifest$Date,
  BindingDensity = manifest$BindingDensity,
  ESTIMATE_Purity = round(manifest$ESTIMATE_Purity, 4),
  ESTIMATE_ImmuneScore = round(manifest$ESTIMATE_ImmuneScore, 2),
  ESTIMATE_StromaScore = round(manifest$ESTIMATE_StromaScore, 2),
  CIBERSORT_Corr = round(manifest$CIBERSORT_Corr, 3),
  CIBERSORT_RMSE = round(manifest$CIBERSORT_RMSE, 3),
  CIBERSORT_P = round(manifest$CIBERSORT_P, 3),
  CIBERSORT_Fit_Pass = manifest$CIBERSORT_Fit_Pass,
  stringsAsFactors = FALSE
)
write.csv(s9_out, file.path(tab_dir, "SuppTable_S9_Complete_Sample_Manifest.csv"), row.names = FALSE)
write.csv(manifest, file.path(tab_dir, "manifest_internal.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Extract raw NanoString RCC counts
# ------------------------------------------------------------------------------
cat("[2/8] Reading raw NanoString RCC counts from GSE224450_RAW.tar...\n")
read_rcc <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  s <- which(trimws(lines) == "<Code_Summary>")
  e <- which(trimws(lines) == "</Code_Summary>")
  block <- lines[(s + 1):(e - 1)]
  block <- block[nzchar(trimws(block))]
  tb <- utils::read.csv(text = paste(block, collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE)
  tb$Count <- as.numeric(tb$Count)
  tb
}

sample_ids_22 <- manifest$sample
members <- utils::untar(rcc_tar, list = TRUE)
sel <- vapply(sample_ids_22, function(sid) {
  hits <- members[startsWith(basename(members), paste0(sid, "_")) & grepl("\\.RCC\\.gz$", members, ignore.case = TRUE)]
  hits[1]
}, character(1))
ex_dir <- tempfile("rcc_")
dir.create(ex_dir)
utils::untar(rcc_tar, files = unname(sel), exdir = ex_dir)
rccs <- lapply(sel, function(m) read_rcc(file.path(ex_dir, m)))
names(rccs) <- names(sel)
unlink(ex_dir, recursive = TRUE, force = TRUE)

ref <- rccs[[1]]
mat22_all <- do.call(cbind, lapply(sample_ids_22, function(sid) rccs[[sid]]$Count))
rownames(mat22_all) <- ref$Name
colnames(mat22_all) <- sample_ids_22
storage.mode(mat22_all) <- "integer"
codeclass <- ref$CodeClass

endo_all_750 <- rownames(mat22_all)[codeclass == "Endogenous"]
hk_names     <- rownames(mat22_all)[codeclass == "Housekeeping"]
endo_730     <- rownames(mat22_all)[codeclass == "Endogenous" & rowSums(mat22_all >= 10) >= 2]
cat(sprintf("  Probes: total=%d, endogenous=%d, tested(>=10 in >=2)=%d, HK=%d\n",
            nrow(mat22_all), length(endo_all_750), length(endo_730), length(hk_names)))

writeLines(endo_all_750, file.path(tab_dir, "io360_endogenous_750.txt"))
writeLines(endo_730, file.path(tab_dir, "io360_tested_730.txt"))

# Helper to run DESeq2 with HK size factors, optional apeglm shrinkage, and Cook's max
run_deseq_model <- function(count_mat, col_df, design_formula, coef_name, endo_genes, hk_genes, do_shrink = TRUE, label = "") {
  model_mat <- count_mat[c(endo_genes, hk_genes), col_df$sample, drop = FALSE]
  rownames(col_df) <- col_df$sample
  dds <- DESeqDataSetFromMatrix(countData = model_mat, colData = col_df, design = design_formula)
  dds <- estimateSizeFactors(dds, controlGenes = which(rownames(dds) %in% hk_genes))
  dds <- tryCatch(
    DESeq(dds, quiet = TRUE),
    error = function(e) {
      message(sprintf("  [WARN] %s failed: %s", label, e$message))
      return(NULL)
    }
  )
  if (is.null(dds)) return(NULL)
  avail_coefs <- resultsNames(dds)
  if (!(coef_name %in% avail_coefs)) {
    message(sprintf("  [WARN] %s coef %s not in [%s]", label, coef_name, paste(avail_coefs, collapse = ", ")))
    return(NULL)
  }
  all_res <- as.data.frame(results(dds, name = coef_name))
  valid_p_all <- sum(!is.na(all_res$pvalue))
  actual_bh_m_all <- sum(!is.na(all_res$padj))
  res_raw <- all_res[endo_genes, ]
  res_raw$gene <- rownames(res_raw)
  res_raw$CI_low <- res_raw$log2FoldChange - 1.96 * res_raw$lfcSE
  res_raw$CI_high <- res_raw$log2FoldChange + 1.96 * res_raw$lfcSE
  # Max Cook's distance per gene across model samples
  cooks_mat <- assays(dds)[["cooks"]][endo_genes, , drop = FALSE]
  res_raw$max_cooks <- apply(cooks_mat, 1, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  res_raw$max_cooks_sample <- apply(cooks_mat, 1, function(x) {
    if (all(is.na(x))) return(NA_character_)
    colnames(cooks_mat)[which.max(x)]
  })
  cooks_thresh <- qf(0.99, ncol(model.matrix(design_formula, data = col_df)),
                     ncol(model_mat) - ncol(model.matrix(design_formula, data = col_df)))
  res_raw$cooks_threshold <- cooks_thresh
  res_raw$cooks_flagged <- !is.na(res_raw$max_cooks) & (res_raw$max_cooks > cooks_thresh)
  # Standard DESeq2 padj applies BH across all 750 modeled probes (730 endo + 20 HK;
  # independentFiltering=TRUE excludes 0 endo probes). For transparency, also store
  # endogenous-only BH (strictly 730 filtered endo probes, excluding 20 HK) as sensitivity.
  res_raw$padj_endo_sens <- p.adjust(res_raw$pvalue, method = "BH")
  # Check if apeglm runs
  res_raw$shrunk_lfc <- NA_real_
  res_raw$shrunk_se <- NA_real_
  if (do_shrink) {
    sh <- tryCatch(
      as.data.frame(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)[endo_genes, ]),
      error = function(e) {
        message(sprintf("  [WARN] apeglm %s failed: %s", label, e$message))
        NULL
      }
    )
    if (!is.null(sh)) {
      res_raw$shrunk_lfc <- sh$log2FoldChange
      res_raw$shrunk_se <- sh$lfcSE
    }
  }
  list(res = res_raw, dds = dds, cooks_thresh = cooks_thresh, coefs = avail_coefs,
       valid_p_all = valid_p_all, actual_bh_m_all = actual_bh_m_all)
}

# Prepare data frames
m21 <- manifest[manifest$Primary_n21_Included, ]
m21$Group_1500 <- factor(m21$Group_1500, levels = c("Low_CP", "High_CP"))
m21$Group_7800 <- factor(m21$Group_7800, levels = c("EBV_low_7800", "EBV_high_7800"))
m21$Stage4C    <- factor(m21$stage4c, levels = c("OtherStage", "Stage4C"))
m21$BOR_Bin    <- factor(m21$BOR_Binary, levels = c("SD_PD", "PR"))
m21$Age_z      <- as.numeric(scale(m21$age))
m21$Purity_z   <- as.numeric(scale(m21$ESTIMATE_Purity))
m21$log10_ebv_z <- as.numeric(scale(m21$log10_ebv_bound))
m21$Stage_Ord_z <- as.numeric(scale(m21$Stage_Ordinal))
m21$Cartridge  <- factor(make.names(m21$CartridgeID))
# Collapsed batch indicator for rare cartridges (<2 samples per group) if needed
m21$ScanYear   <- factor(substr(as.character(m21$Date), 1, 4))

m22 <- manifest
m22$Legacy_Group_n22 <- factor(m22$Legacy_Group_n22, levels = c("Low_CP", "High_CP"))
m22$BOR_Bin <- factor(m22$BOR_Binary, levels = c("SD_PD", "PR"))

# ------------------------------------------------------------------------------
# 3. Primary, Alternative Threshold (7,800), Continuous, BOR, Age, Stage, Batch, Purity DESeq2
# ------------------------------------------------------------------------------
cat("[3/8] Running all DESeq2 models with apeglm shrinkage & Cook's diagnostics...\n")

r_1500_n21 <- run_deseq_model(mat22_all, m21, ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "n21_1500")
r_7800_n21 <- run_deseq_model(mat22_all, m21, ~ Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", endo_730, hk_names, TRUE, "n21_7800")
r_1500_n22 <- run_deseq_model(mat22_all, m22, ~ Legacy_Group_n22, "Legacy_Group_n22_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "n22_1500")
r_bor_n21  <- run_deseq_model(mat22_all, m21, ~ BOR_Bin, "BOR_Bin_PR_vs_SD_PD", endo_730, hk_names, TRUE, "n21_BOR")
r_bor_n22  <- run_deseq_model(mat22_all, m22, ~ BOR_Bin, "BOR_Bin_PR_vs_SD_PD", endo_730, hk_names, TRUE, "n22_BOR")
r_cont_n21 <- run_deseq_model(mat22_all, m21, ~ log10_ebv_z, "log10_ebv_z", endo_730, hk_names, TRUE, "n21_cont_ebv")

r_age_1500 <- run_deseq_model(mat22_all, m21, ~ Age_z + Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "n21_age_1500")
r_age_7800 <- run_deseq_model(mat22_all, m21, ~ Age_z + Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", endo_730, hk_names, TRUE, "n21_age_7800")

r_s4c_1500 <- run_deseq_model(mat22_all, m21, ~ Stage4C + Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "n21_stage4c_1500")
r_sord_1500 <- run_deseq_model(mat22_all, m21, ~ Stage_Ord_z + Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "n21_stageord_1500")
r_s4c_7800 <- run_deseq_model(mat22_all, m21, ~ Stage4C + Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", endo_730, hk_names, TRUE, "n21_stage4c_7800")

# Stage-matched / restricted subsets for ~1500
m_nonivc <- m21[m21$stage != "4C", ]
m_s3_4b  <- m21[m21$stage %in% c("3", "4A", "4B"), ]
m_s4a_4b <- m21[m21$stage %in% c("4A", "4B"), ]
r_nonivc <- run_deseq_model(mat22_all, m_nonivc, ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "non_ivc_n10")
r_s3_4b  <- run_deseq_model(mat22_all, m_s3_4b,  ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "stage3_4b_n9")
r_s4a_4b <- run_deseq_model(mat22_all, m_s4a_4b, ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "stage4a_4b_n8")

# Batch & Purity adjusted models
r_batch_1500 <- run_deseq_model(mat22_all, m21, ~ Cartridge + Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "batch_1500")
r_batch_7800 <- run_deseq_model(mat22_all, m21, ~ Cartridge + Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", endo_730, hk_names, TRUE, "batch_7800")
r_pur_1500   <- run_deseq_model(mat22_all, m21, ~ Purity_z + Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, "purity_1500")
r_pur_7800   <- run_deseq_model(mat22_all, m21, ~ Purity_z + Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", endo_730, hk_names, TRUE, "purity_7800")

# Exact-uncensored n=16 continuous DESeq2
m16 <- m21[m21$ebv_censored == "exact", ]
m16$log10_ebv_z <- as.numeric(scale(log10(m16$ebv_num)))
r_cont_n16 <- run_deseq_model(mat22_all, m16, ~ log10_ebv_z, "log10_ebv_z", endo_730, hk_names, TRUE, "n16_cont_ebv")

# Save normalized counts and blind rlog for n=21 and n=22
norm21 <- counts(r_1500_n21$dds, normalized = TRUE)[endo_730, m21$sample, drop = FALSE]
norm22 <- counts(r_1500_n22$dds, normalized = TRUE)[endo_730, m22$sample, drop = FALSE]
dds21_b <- DESeqDataSetFromMatrix(countData = mat22_all[c(endo_730, hk_names), m21$sample], colData = m21, design = ~ 1)
dds21_b <- estimateSizeFactors(dds21_b, controlGenes = which(rownames(dds21_b) %in% hk_names))
rlog21  <- assay(rlog(dds21_b, blind = TRUE))[endo_730, m21$sample, drop = FALSE]

write.csv(norm21, file.path(tab_dir, "norm_counts_n21.csv"))
write.csv(norm22, file.path(tab_dir, "norm_counts_n22.csv"))
write.csv(rlog21, file.path(tab_dir, "rlog_n21_blind.csv"))

save_res <- function(obj, fname) {
  if (!is.null(obj)) write.csv(obj$res, file.path(tab_dir, fname), row.names = FALSE)
}
save_res(r_1500_n21, "deseq2_n21_1500.csv")
save_res(r_7800_n21, "deseq2_n21_7800.csv")
save_res(r_1500_n22, "deseq2_n22_1500.csv")
save_res(r_bor_n21,  "deseq2_n21_bor.csv")
save_res(r_bor_n22,  "deseq2_n22_bor.csv")
save_res(r_cont_n21, "deseq2_n21_continuous_ebv.csv")
save_res(r_cont_n16, "deseq2_n16_continuous_ebv.csv")
save_res(r_age_1500, "deseq2_n21_age_adj_1500.csv")
save_res(r_age_7800, "deseq2_n21_age_adj_7800.csv")
save_res(r_s4c_1500, "deseq2_n21_stage4c_adj_1500.csv")
save_res(r_sord_1500,"deseq2_n21_stage_ord_adj_1500.csv")
save_res(r_s4c_7800, "deseq2_n21_stage4c_adj_7800.csv")
save_res(r_nonivc,   "deseq2_non_ivc_n10.csv")
save_res(r_s3_4b,    "deseq2_stage3_4b_n9.csv")
save_res(r_s4a_4b,   "deseq2_stage4a_4b_n8.csv")
save_res(r_batch_1500, "deseq2_n21_batch_adj_1500.csv")
save_res(r_batch_7800, "deseq2_n21_batch_adj_7800.csv")
save_res(r_pur_1500,   "deseq2_n21_purity_adj_1500.csv")
save_res(r_pur_7800,   "deseq2_n21_purity_adj_7800.csv")

# Print model summaries right away
count_sig <- function(obj, nm, low_n, high_n) {
  if (is.null(obj)) return(data.frame(Model=nm, Low_n=low_n, High_n=high_n, Strict_Total=NA, Strict_Up=NA, Strict_Down=NA, FDR05_Total=NA, Shrunk_Strict=NA))
  df <- obj$res
  st <- !is.na(df$padj) & df$padj < 0.01 & abs(df$log2FoldChange) > 2
  sh_st <- !is.na(df$padj) & !is.na(df$shrunk_lfc) & df$padj < 0.01 & abs(df$shrunk_lfc) > 2
  fdr05 <- !is.na(df$padj) & df$padj < 0.05
  data.frame(
    Model = nm,
    Low_n = low_n, High_n = high_n,
    Strict_Total = sum(st),
    Strict_Up = sum(st & df$log2FoldChange > 2),
    Strict_Down = sum(st & df$log2FoldChange < -2),
    FDR05_Total = sum(fdr05),
    Shrunk_Strict = sum(sh_st),
    Shrunk_Up = sum(sh_st & df$shrunk_lfc > 2),
    Shrunk_Down = sum(sh_st & df$shrunk_lfc < -2),
    stringsAsFactors = FALSE
  )
}

model_sum <- rbind(
  count_sig(r_1500_n21,   "Post hoc n=21 ~1,500 (High vs Low)", 4, 17),
  count_sig(r_7800_n21,   "Numerical 7,800 copies/mL sens. n=21 (9 vs 12)", 9, 12),
  count_sig(r_1500_n22,   "Legacy n=22 ~1,500 (GSM7024424 in Low)", 5, 17),
  count_sig(r_cont_n21,   "Primary continuous log10(EBV) n=21 (per SD)", 21, 0),
  count_sig(r_cont_n16,   "Continuous log10(EBV) exact n=16 (per SD)", 16, 0),
  count_sig(r_bor_n21,    "BOR n=21 (PR vs SD/PD)", 13, 8),
  count_sig(r_bor_n22,    "BOR n=22 (PR vs SD/PD)", 13, 9),
  count_sig(r_age_1500,   "Age-adjusted n=21 ~1,500", 4, 17),
  count_sig(r_age_7800,   "Age-adjusted n=21 7,800 copies/mL", 9, 12),
  count_sig(r_s4c_1500,   "Stage IVC-adjusted n=21 ~1,500", 4, 17),
  count_sig(r_sord_1500,  "Stage-ordinal-adjusted n=21 ~1,500", 4, 17),
  count_sig(r_s4c_7800,   "Stage IVC-adjusted n=21 7,800 copies/mL", 9, 12),
  count_sig(r_nonivc,     "Non-Stage IVC n=10 (II-IVB: 4 vs 6)", 4, 6),
  count_sig(r_s3_4b,      "Stage III-IVB n=9 (4 vs 5)", 4, 5),
  count_sig(r_s4a_4b,     "Stage IVA-IVB restricted n=8 (Low 2/2 vs High 1/3)", 4, 4),
  count_sig(r_batch_1500, "Cartridge-adjusted n=21 ~1,500", 4, 17),
  count_sig(r_batch_7800, "Cartridge-adjusted n=21 7,800 copies/mL", 9, 12),
  count_sig(r_pur_1500,   "ESTIMATE Purity-adj. n=21 ~1,500 (same-matrix)", 4, 17),
  count_sig(r_pur_7800,   "ESTIMATE Purity-adj. n=21 7,800 copies/mL", 9, 12)
)
write.csv(model_sum, file.path(tab_dir, "stage_sensitivity_summary.csv"), row.names = FALSE)
print(model_sum)

# Programmatic DESeq2 BH scope & independentFiltering audit across all 19 models
s13_models <- c(
  "Continuous log10(EBV) n=21",
  "Numerical 7,800 cp/mL n=21",
  "Post hoc n=21 ~1,500",
  "BOR n=21 (PR vs SD/PD)",
  "Age-adj n=21 ~1,500",
  "Stage IVC-adj n=21 ~1,500",
  "Stage IVA-IVB restr. n=8",
  "Cartridge-adj n=21 ~1,500",
  "Purity-adj n=21 ~1,500"
)
bh_audit_one <- function(obj, nm) {
  df <- obj$res
  na_pv <- sum(is.na(df$pvalue))
  na_pd <- sum(is.na(df$padj))
  valid_p_endo <- sum(!is.na(df$pvalue))
  actual_bh_endo <- sum(!is.na(df$padj_endo_sens))
  bh_q05_750 <- sum(!is.na(df$padj) & df$padj < 0.05)
  st_750 <- sum(!is.na(df$padj) & df$padj < 0.01 & abs(df$log2FoldChange) > 2)
  st_730 <- sum(!is.na(df$padj_endo_sens) & df$padj_endo_sens < 0.01 & abs(df$log2FoldChange) > 2)
  sh_750 <- sum(!is.na(df$padj) & !is.na(df$shrunk_lfc) & df$padj < 0.01 & abs(df$shrunk_lfc) > 2)
  sh_730 <- sum(!is.na(df$padj_endo_sens) & !is.na(df$shrunk_lfc) & df$padj_endo_sens < 0.01 & abs(df$shrunk_lfc) > 2)
  data.frame(
    Model = nm,
    Modeled_Probes = nrow(obj$dds),
    Endo_Probes = nrow(df),
    Valid_p_Endo = valid_p_endo,
    Actual_BH_m_DESeq2 = obj$actual_bh_m_all,
    Actual_BH_m_EndoOnly = actual_bh_endo,
    NA_from_IndepFilter = na_pd - na_pv,
    BH_q05_750 = bh_q05_750,
    Strict_750 = st_750,
    Strict_730 = st_730,
    Shrunk_750 = sh_750,
    Shrunk_730 = sh_730,
    In_Table_S13 = ifelse(nm %in% s13_models, "Yes", "No"),
    stringsAsFactors = FALSE
  )
}
bh_scope_df <- rbind(
  bh_audit_one(r_1500_n21,   "Post hoc n=21 ~1,500"),
  bh_audit_one(r_7800_n21,   "Numerical 7,800 cp/mL n=21"),
  bh_audit_one(r_1500_n22,   "Legacy n=22 ~1,500"),
  bh_audit_one(r_cont_n21,   "Continuous log10(EBV) n=21"),
  bh_audit_one(r_cont_n16,   "Continuous log10(EBV) n=16"),
  bh_audit_one(r_bor_n21,    "BOR n=21 (PR vs SD/PD)"),
  bh_audit_one(r_bor_n22,    "BOR n=22 (PR vs SD/PD)"),
  bh_audit_one(r_age_1500,   "Age-adj n=21 ~1,500"),
  bh_audit_one(r_age_7800,   "Age-adj n=21 7,800 cp/mL"),
  bh_audit_one(r_s4c_1500,   "Stage IVC-adj n=21 ~1,500"),
  bh_audit_one(r_sord_1500,  "Stage-ord-adj n=21 ~1,500"),
  bh_audit_one(r_s4c_7800,   "Stage IVC-adj n=21 7,800 cp/mL"),
  bh_audit_one(r_nonivc,     "Non-Stage IVC n=10"),
  bh_audit_one(r_s3_4b,      "Stage III-IVB n=9"),
  bh_audit_one(r_s4a_4b,     "Stage IVA-IVB restr. n=8"),
  bh_audit_one(r_batch_1500, "Cartridge-adj n=21 ~1,500"),
  bh_audit_one(r_batch_7800, "Cartridge-adj n=21 7,800 cp/mL"),
  bh_audit_one(r_pur_1500,   "Purity-adj n=21 ~1,500"),
  bh_audit_one(r_pur_7800,   "Purity-adj n=21 7,800 cp/mL")
)
write.csv(bh_scope_df, file.path(tab_dir, "deseq2_bh_scope_audit.csv"), row.names = FALSE)
cat("\nDESeq2 BH Scope & Independent-Filtering Audit:\n")
print(bh_scope_df)

# Side-by-side comparison of 24 headline genes: Primary n=21 vs Legacy n=22
r21_df <- r_1500_n21$res
r22_df <- r_1500_n22$res
s7g <- data.frame(
  Gene = headline_genes,
  Direction = ifelse(headline_genes %in% headline_up, "Up", "Down"),
  n21_Raw_LFC = round(r21_df[headline_genes, "log2FoldChange"], 3),
  n21_Shrunk_LFC = round(r21_df[headline_genes, "shrunk_lfc"], 3),
  n21_BH_q = r21_df[headline_genes, "padj"],
  n22_Raw_LFC = round(r22_df[headline_genes, "log2FoldChange"], 3),
  n22_Shrunk_LFC = round(r22_df[headline_genes, "shrunk_lfc"], 3),
  n22_BH_q = r22_df[headline_genes, "padj"],
  Delta_Raw_LFC = round(r21_df[headline_genes, "log2FoldChange"] - r22_df[headline_genes, "log2FoldChange"], 3),
  stringsAsFactors = FALSE
)
write.csv(s7g, file.path(tab_dir, "SuppTable_S7G_n21_vs_n22_Headline_Comparison.csv"), row.names = FALSE)
cat("\nSaved SuppTable_S7G_n21_vs_n22_Headline_Comparison.csv (24 headline genes: n=21 vs n=22)\n")

# Collinearity diagnostics (kappa & VIF)
cat("\n[4/8] Computing design-matrix collinearity diagnostics (kappa & VIF)...\n")
get_collin <- function(df, form_str, lm_str, label) {
  X <- model.matrix(as.formula(form_str), data = df)
  kap <- kappa(X, exact = TRUE)
  # Linear model with dummy numeric outcome strictly to extract covariate VIFs
  tmp <- df
  tmp$y_dum <- seq_len(nrow(df))
  fit <- lm(as.formula(paste("y_dum", lm_str)), data = tmp)
  vf <- tryCatch(car::vif(fit), error = function(e) NULL)
  if (is.matrix(vf)) {
    vf_str <- paste(sprintf("%s=%.2f", rownames(vf), vf[, "GVIF^(1/(2*Df))"]), collapse = "; ")
    max_vif <- max(vf[, "GVIF^(1/(2*Df))"]^2)
  } else if (!is.null(vf)) {
    vf_str <- paste(sprintf("%s=%.2f", names(vf), vf), collapse = "; ")
    max_vif <- max(vf)
  } else {
    vf_str <- "NA"; max_vif <- NA_real_
  }
  # Check rank
  rnk <- qr(X)$rank
  data.frame(
    Model = label,
    n = nrow(df),
    Design_Cols = ncol(X),
    Rank = rnk,
    Condition_Number_Kappa = round(kap, 2),
    Max_VIF = round(max_vif, 2),
    VIF_Details = vf_str,
    stringsAsFactors = FALSE
  )
}
collin_df <- rbind(
  get_collin(m21, "~ Group_1500 + Stage4C",     "~ Group_1500 + Stage4C",     "~ Group_1500 + Stage4C"),
  get_collin(m21, "~ Group_1500 + Stage_Ord_z", "~ Group_1500 + Stage_Ord_z", "~ Group_1500 + Stage_Ordinal"),
  get_collin(m21, "~ Group_7800 + Stage4C",     "~ Group_7800 + Stage4C",     "~ Group_7800 + Stage4C"),
  get_collin(m21, "~ Group_1500 + Age_z",       "~ Group_1500 + Age_z",       "~ Group_1500 + Age"),
  get_collin(m21, "~ Group_1500 + Purity_z",    "~ Group_1500 + Purity_z",    "~ Group_1500 + ESTIMATE_Purity"),
  get_collin(m21, "~ Group_1500 + Cartridge",   "~ Group_1500 + Cartridge",   "~ Group_1500 + CartridgeID"),
  get_collin(m21, "~ Group_7800 + Cartridge",   "~ Group_7800 + Cartridge",   "~ Group_7800 + CartridgeID")
)
write.csv(collin_df, file.path(tab_dir, "stage_collinearity_diagnostics.csv"), row.names = FALSE)
print(collin_df)

# Batch Fisher tests
ct1500 <- table(m21$CartridgeID, m21$Group_1500)
ct7800 <- table(m21$CartridgeID, m21$Group_7800)
batch_ft <- data.frame(
  Comparison = c("CartridgeID vs Group_1500 (n=21)", "CartridgeID vs Group_7800 (n=21)"),
  Fisher_p = c(fisher.test(ct1500)$p.value, fisher.test(ct7800)$p.value),
  stringsAsFactors = FALSE
)
write.csv(batch_ft, file.path(tab_dir, "batch_crosstabs.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(ct1500), file.path(tab_dir, "batch_crosstab_1500.csv"))
write.csv(as.data.frame.matrix(ct7800), file.path(tab_dir, "batch_crosstab_7800.csv"))

# ------------------------------------------------------------------------------
# 4. Count-floor sensitivity, Drop-one Low_CP, Cook's diagnostics & Per-sample counts
# ------------------------------------------------------------------------------
cat("[5/8] Running count-floor sensitivity, drop-one Low_CP & per-sample normalized counts...\n")
floor_rows <- list()
for (min_s in c(2, 3, 4, 5)) {
  genes_k <- rownames(mat22_all)[codeclass == "Endogenous" & rowSums(mat22_all[, m21$sample] >= 10) >= min_s]
  r15 <- run_deseq_model(mat22_all, m21, ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", genes_k, hk_names, TRUE, paste0("floor", min_s, "_1500"))
  r78 <- run_deseq_model(mat22_all, m21, ~ Group_7800, "Group_7800_EBV_high_7800_vs_EBV_low_7800", genes_k, hk_names, TRUE, paste0("floor", min_s, "_7800"))
  s15 <- r15$res
  s78 <- r78$res
  floor_rows[[length(floor_rows) + 1]] <- data.frame(
    Min_Samples_ge10 = min_s,
    Tested_Genes = length(genes_k),
    Strict_1500_Total = sum(!is.na(s15$padj) & s15$padj < 0.01 & abs(s15$log2FoldChange) > 2),
    Strict_1500_Up    = sum(!is.na(s15$padj) & s15$padj < 0.01 & s15$log2FoldChange > 2),
    Strict_1500_Down  = sum(!is.na(s15$padj) & s15$padj < 0.01 & s15$log2FoldChange < -2),
    Shrunk_Strict_1500 = sum(!is.na(s15$padj) & !is.na(s15$shrunk_lfc) & s15$padj < 0.01 & abs(s15$shrunk_lfc) > 2),
    Strict_7800_Total = sum(!is.na(s78$padj) & s78$padj < 0.01 & abs(s78$log2FoldChange) > 2),
    FDR05_7800_Total  = sum(!is.na(s78$padj) & s78$padj < 0.05),
    CXCL8_1500_lfc = if ("CXCL8" %in% s15$gene) round(s15[s15$gene=="CXCL8","log2FoldChange"], 2) else NA,
    CXCL8_1500_q   = if ("CXCL8" %in% s15$gene) s15[s15$gene=="CXCL8","padj"] else NA,
    S100A8_1500_lfc = if ("S100A8" %in% s15$gene) round(s15[s15$gene=="S100A8","log2FoldChange"], 2) else NA,
    CCL21_1500_lfc  = if ("CCL21" %in% s15$gene) round(s15[s15$gene=="CCL21","log2FoldChange"], 2) else NA,
    stringsAsFactors = FALSE
  )
}
floor_df <- do.call(rbind, floor_rows)
write.csv(floor_df, file.path(tab_dir, "filter_floor_sensitivity.csv"), row.names = FALSE)
print(floor_df)

# Drop-one Low_CP influence for all 24 headline genes
low_ids <- m21$sample[m21$Group_1500 == "Low_CP"]
drop_rows <- list()
for (lid in low_ids) {
  sub_df <- m21[m21$sample != lid, ]
  rd <- run_deseq_model(mat22_all, sub_df, ~ Group_1500, "Group_1500_High_CP_vs_Low_CP", endo_730, hk_names, TRUE, paste0("drop_", lid))
  df_g <- rd$res[rd$res$gene %in% headline_genes, ]
  df_g$Dropped_Sample <- lid
  df_g$Dropped_EBV <- manifest$ebv_dna_record[manifest$sample == lid]
  df_g$Dropped_Stage <- manifest$AJCC_Stage[manifest$sample == lid]
  drop_rows[[lid]] <- df_g[, c("Dropped_Sample", "Dropped_EBV", "Dropped_Stage", "gene", "log2FoldChange", "shrunk_lfc", "pvalue", "padj")]
}
drop_df <- do.call(rbind, drop_rows)
write.csv(drop_df, file.path(tab_dir, "drop_one_lowcp_influence.csv"), row.names = FALSE)

# Cook's diagnostics for headline genes in primary n=21 ~1,500
cooks_df <- r_1500_n21$res[r_1500_n21$res$gene %in% headline_genes,
                           c("gene", "baseMean", "log2FoldChange", "shrunk_lfc", "lfcSE", "shrunk_se", "pvalue", "padj", "max_cooks", "max_cooks_sample", "cooks_threshold", "cooks_flagged")]
write.csv(cooks_df, file.path(tab_dir, "cooks_diagnostics_headline.csv"), row.names = FALSE)

# Per-sample normalized counts across ALL 22 samples for headline 24 genes
h_norm22 <- as.data.frame(round(norm22[headline_genes, ], 2))
low4_ids <- m21$sample[m21$Group_1500 == "Low_CP"]
high17_ids <- m21$sample[m21$Group_1500 == "High_CP"]
summary_cols <- data.frame(
  Gene = headline_genes,
  Direction_1500 = ifelse(headline_genes %in% headline_up, "Higher in High_CP", "Lower in High_CP"),
  Low_CP_n4_Median = apply(norm21[headline_genes, low4_ids], 1, median),
  Low_CP_n4_Min_Max = apply(norm21[headline_genes, low4_ids], 1, function(x) sprintf("%.1f-%.1f", min(x), max(x))),
  Low_CP_n4_Raw_lt10 = apply(mat22_all[headline_genes, low4_ids], 1, function(x) sum(x < 10)),
  High_CP_n17_Median = apply(norm21[headline_genes, high17_ids], 1, median),
  High_CP_n17_Min_Max = apply(norm21[headline_genes, high17_ids], 1, function(x) sprintf("%.1f-%.1f", min(x), max(x))),
  High_CP_n17_Raw_lt10 = apply(mat22_all[headline_genes, high17_ids], 1, function(x) sum(x < 10)),
  stringsAsFactors = FALSE
)
persamp_df <- cbind(summary_cols, h_norm22)
write.csv(persamp_df, file.path(tab_dir, "SuppTable_PerSample_Normalized_Counts_Headline.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Continuous log10(EBV DNA) across ALL 730 probes & Clinical BOR endpoint audit
# ------------------------------------------------------------------------------
cat("[6/8] Computing continuous log10(EBV DNA) across 730 probes & BOR clinical endpoint...\n")
ebv_b <- m21$log10_ebv_bound
ebv_h <- m21$log10_ebv_half
ex_idx <- m21$ebv_censored == "exact"
hi_idx <- m21$Group_1500 == "High_CP"

cont_list <- lapply(endo_730, function(g) {
  y <- as.numeric(rlog21[g, m21$sample])
  sp_b <- suppressWarnings(cor.test(ebv_b, y, method = "spearman", exact = FALSE))
  sp_h <- suppressWarnings(cor.test(ebv_h, y, method = "spearman", exact = FALSE))
  kt_b <- suppressWarnings(cor.test(ebv_b, y, method = "kendall", exact = FALSE))
  sp_e <- suppressWarnings(cor.test(log10(m21$ebv_num[ex_idx]), y[ex_idx], method = "spearman", exact = FALSE))
  sp_hi <- suppressWarnings(cor.test(ebv_b[hi_idx], y[hi_idx], method = "spearman", exact = FALSE))
  data.frame(
    Gene = g,
    Spearman_rho_n21 = unname(sp_b$estimate),
    Spearman_p_n21 = sp_b$p.value,
    Spearman_rho_halfLOD_n21 = unname(sp_h$estimate),
    Spearman_p_halfLOD_n21 = sp_h$p.value,
    Kendall_tau_n21 = unname(kt_b$estimate),
    Kendall_p_n21 = kt_b$p.value,
    Spearman_rho_exact16 = unname(sp_e$estimate),
    Spearman_p_exact16 = sp_e$p.value,
    Spearman_rho_HighCP17 = unname(sp_hi$estimate),
    Spearman_p_HighCP17 = sp_hi$p.value,
    stringsAsFactors = FALSE
  )
})
cont730 <- do.call(rbind, cont_list)
cont730$BH_q_730 <- p.adjust(cont730$Spearman_p_n21, method = "BH")
cont730$BH_q_halfLOD_730 <- p.adjust(cont730$Spearman_p_halfLOD_n21, method = "BH")
cont730$BH_q_exact16_730 <- p.adjust(cont730$Spearman_p_exact16, method = "BH")
cont730 <- merge(cont730, r_cont_n21$res[, c("gene", "log2FoldChange", "shrunk_lfc", "padj")],
                 by.x = "Gene", by.y = "gene", all.x = TRUE)
colnames(cont730)[(ncol(cont730)-2):ncol(cont730)] <- c("DESeq2_LFC_per_SD_EBV", "DESeq2_Shrunk_LFC_per_SD_EBV", "DESeq2_cont_BH_q")
cont730 <- cont730[order(cont730$Spearman_p_n21), ]
write.csv(cont730, file.path(tab_dir, "continuous_ebv_all730.csv"), row.names = FALSE)
write.csv(cont730[cont730$Gene %in% headline_genes, ], file.path(tab_dir, "continuous_ebv_headline.csv"), row.names = FALSE)
cat(sprintf("  Continuous Spearman q<0.05 (bound/half/exact): %d / %d / %d | p<0.05: %d\n",
            sum(cont730$BH_q_730 < 0.05), sum(cont730$BH_q_halfLOD_730 < 0.05),
            sum(cont730$BH_q_exact16_730 < 0.05), sum(cont730$Spearman_p_n21 < 0.05)))

# Clinical endpoint BOR Fisher tests & ROC
run_bor_fisher <- function(df, grp_col, low_lbl, high_lbl, label) {
  sub <- df[df[[grp_col]] %in% c(low_lbl, high_lbl), ]
  tab_pr <- matrix(c(
    sum(sub[[grp_col]] == low_lbl & sub$BOR == "PR"),
    sum(sub[[grp_col]] == low_lbl & sub$BOR != "PR"),
    sum(sub[[grp_col]] == high_lbl & sub$BOR == "PR"),
    sum(sub[[grp_col]] == high_lbl & sub$BOR != "PR")
  ), nrow = 2, byrow = TRUE)
  ft_pr <- fisher.test(tab_pr)
  tab_dc <- matrix(c(
    sum(sub[[grp_col]] == low_lbl & sub$BOR %in% c("PR", "SD")),
    sum(sub[[grp_col]] == low_lbl & sub$BOR == "PD"),
    sum(sub[[grp_col]] == high_lbl & sub$BOR %in% c("PR", "SD")),
    sum(sub[[grp_col]] == high_lbl & sub$BOR == "PD")
  ), nrow = 2, byrow = TRUE)
  ft_dc <- fisher.test(tab_dc)
  data.frame(
    Stratification = label,
    Low_n = sum(sub[[grp_col]] == low_lbl),
    Low_PR = tab_pr[1,1], Low_SD = sum(sub[[grp_col]] == low_lbl & sub$BOR == "SD"), Low_PD = tab_pr[1,2] - sum(sub[[grp_col]] == low_lbl & sub$BOR == "SD"),
    Low_ORR_pct = round(100 * tab_pr[1,1] / sum(tab_pr[1,]), 1),
    High_n = sum(sub[[grp_col]] == high_lbl),
    High_PR = tab_pr[2,1], High_SD = sum(sub[[grp_col]] == high_lbl & sub$BOR == "SD"), High_PD = tab_pr[2,2] - sum(sub[[grp_col]] == high_lbl & sub$BOR == "SD"),
    High_ORR_pct = round(100 * tab_pr[2,1] / sum(tab_pr[2,]), 1),
    PR_Fisher_OR = round(unname(ft_pr$estimate), 2),
    PR_OR_CI_low = round(ft_pr$conf.int[1], 2),
    PR_OR_CI_high = round(ft_pr$conf.int[2], 2),
    PR_Fisher_p = round(ft_pr$p.value, 4),
    DCR_Fisher_p = round(ft_dc$p.value, 4),
    stringsAsFactors = FALSE
  )
}
bor_sum <- rbind(
  run_bor_fisher(m21, "Group_7800", "EBV_low_7800", "EBV_high_7800", "n=21 at 7,800 cutoff"),
  run_bor_fisher(m21, "Group_1500", "Low_CP", "High_CP", "n=21 at ~1,500 cutoff"),
  run_bor_fisher(m22, "Legacy_Group_n22", "Low_CP", "High_CP", "n=22 legacy ~1,500 cutoff")
)
# ROC of log10(EBV DNA) predicting PR (lower EBV -> higher PR)
roc_obj <- suppressMessages(roc(response = factor(m21$BOR_Binary, levels = c("SD_PD", "PR")),
                                predictor = -m21$log10_ebv_bound, direction = "<"))
ci_auc <- as.numeric(ci.auc(roc_obj))
youden <- coords(roc_obj, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
bor_roc <- data.frame(
  Cohort = "n=21 numeric EBV predicting PR",
  AUC = round(as.numeric(auc(roc_obj)), 3),
  CI_low = round(ci_auc[1], 3),
  CI_high = round(ci_auc[3], 3),
  Youden_EBV_copies_mL = round(10^(-youden$threshold[1]), 0),
  Sensitivity = round(youden$sensitivity[1], 3),
  Specificity = round(youden$specificity[1], 3),
  stringsAsFactors = FALSE
)
write.csv(bor_sum, file.path(tab_dir, "clinical_endpoint_bor_summary.csv"), row.names = FALSE)
write.csv(bor_roc, file.path(tab_dir, "clinical_endpoint_bor_roc.csv"), row.names = FALSE)
print(bor_sum)
print(bor_roc)

# ------------------------------------------------------------------------------
# 6. LM22 Per-Cell-Type Coverage & Multi-Method Deconvolution (n=21, ~1500 & 7800)
# ------------------------------------------------------------------------------
cat("[7/8] Auditing LM22 per-cell-type signature coverage & multi-method deconvolution...\n")
lm22_path <- if (file.exists(lm22_local)) lm22_local else system.file("extdata", "LM22.txt", package = "CIBERSORT")
lm22 <- read.delim(lm22_path, row.names = 1, check.names = FALSE)
in_750 <- rownames(lm22) %in% endo_all_750
in_730 <- rownames(lm22) %in% endo_730
cat(sprintf("  LM22 overall overlap: %d/%d (%.1f%%) in IO360 750; %d/%d (%.1f%%) in tested 730\n",
            sum(in_750), nrow(lm22), 100*mean(in_750), sum(in_730), nrow(lm22), 100*mean(in_730)))

# Per-cell-type signature coverage:
# Definition A: top-1 cell type (row max in LM22)
# Definition B: enriched marker (>=2x row median, standard lineage-enriched definition)
row_max_col <- colnames(lm22)[apply(lm22, 1, which.max)]
row_med <- apply(lm22, 1, median)
cov_rows <- lapply(colnames(lm22), function(ct) {
  top_genes <- rownames(lm22)[row_max_col == ct]
  enr_genes <- rownames(lm22)[lm22[[ct]] >= 2 * pmax(row_med, 1)]
  # Note: compute both top-1 (disjoint) and >=2x median (allowing shared lineage markers)
  absent_top <- setdiff(top_genes, endo_all_750)
  present_top <- intersect(top_genes, endo_all_750)
  absent_enr <- setdiff(enr_genes, endo_all_750)
  present_enr <- intersect(enr_genes, endo_all_750)
  data.frame(
    Cell_Type = ct,
    Top1_LM22_Genes = length(top_genes),
    Top1_In_IO360_750 = length(present_top),
    Top1_Coverage_Pct = round(100 * length(present_top) / max(length(top_genes), 1), 1),
    Top1_In_Tested_730 = sum(top_genes %in% endo_730),
    Enriched_LM22_Genes = length(enr_genes),
    Enriched_In_IO360_750 = length(present_enr),
    Enriched_Coverage_Pct = round(100 * length(present_enr) / max(length(enr_genes), 1), 1),
    Present_Top1_Examples = paste(head(sort(present_top), 6), collapse = ", "),
    Absent_Top1_Examples = paste(head(sort(absent_top), 8), collapse = ", "),
    stringsAsFactors = FALSE
  )
})
lm22_cov <- do.call(rbind, cov_rows)
lm22_cov <- lm22_cov[order(lm22_cov$Top1_Coverage_Pct), ]
write.csv(lm22_cov, file.path(tab_dir, "SuppTable_LM22_PerCellType_Coverage.csv"), row.names = FALSE)
print(lm22_cov[, c("Cell_Type", "Top1_LM22_Genes", "Top1_In_IO360_750", "Top1_Coverage_Pct", "Enriched_LM22_Genes", "Enriched_In_IO360_750", "Enriched_Coverage_Pct")])

# Check core bulk DEGs and canonical neutrophil markers in LM22 & IO360
check_genes <- c("S100A8", "S100A9", "CXCL8", "SLC11A1", "CXCL2", "CCL21", "VCAM1",
                 "FCGR3B", "CXCR1", "LST1", "CST7", "CAMP", "HK3", "MNDA", "PGLYRP1",
                 "CSF3R", "TREM1", "IL1B", "S100A12", "IL6", "IL17A")
gene_audit <- data.frame(
  Gene = check_genes,
  In_LM22 = check_genes %in% rownames(lm22),
  In_IO360_750 = check_genes %in% endo_all_750,
  In_Tested_730 = check_genes %in% endo_730,
  LM22_Top_Cell_Type = ifelse(check_genes %in% rownames(lm22), row_max_col[match(check_genes, rownames(lm22))], "Absent"),
  stringsAsFactors = FALSE
)
write.csv(gene_audit, file.path(tab_dir, "lm22_marker_overlap_audit.csv"), row.names = FALSE)

# Multi-method deconvolution Wilcoxon tests in n=21 under BOTH ~1500 & 7800
load_score_mat <- function(path, is_cib = FALSE) {
  if (is_cib) {
    df <- read.csv(path, row.names = 1, check.names = FALSE)
    df <- df[, 1:22, drop = FALSE]
    return(as.data.frame(t(df)))
  } else {
    df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(df) <- df$cell_type
    return(df[, -1, drop = FALSE])
  }
}

run_deconv_group <- function(mat, df_meta, grp_col, low_lbl, high_lbl, method_name, cov_pct) {
  low_s <- df_meta$sample[df_meta[[grp_col]] == low_lbl]
  high_s <- df_meta$sample[df_meta[[grp_col]] == high_lbl]
  rows <- lapply(rownames(mat), function(ct) {
    xl <- as.numeric(mat[ct, low_s])
    xh <- as.numeric(mat[ct, high_s])
    pv <- if (length(unique(c(xl, xh))) <= 1) NA_real_ else suppressWarnings(wilcox.test(xh, xl)$p.value)
    data.frame(
      Method = method_name,
      Stratification = grp_col,
      Signature_Coverage_Pct = cov_pct,
      Cell_or_Score = ct,
      Low_Mean = mean(xl, na.rm = TRUE),
      Low_Median = median(xl, na.rm = TRUE),
      High_Mean = mean(xh, na.rm = TRUE),
      High_Median = median(xh, na.rm = TRUE),
      High_minus_Low = mean(xh, na.rm = TRUE) - mean(xl, na.rm = TRUE),
      Wilcoxon_p = pv,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$BH_q <- p.adjust(out$Wilcoxon_p, method = "BH")
  out
}

deconv_mats <- list(
  list(name = "CIBERSORT",   mat = load_score_mat(cib_csv, TRUE),  cov = round(100*mean(in_750), 1)),
  list(name = "MCP-counter", mat = load_score_mat(mcp_csv, FALSE), cov = NA_real_),
  list(name = "EPIC",        mat = load_score_mat(epic_csv, FALSE), cov = 24.6),
  list(name = "quanTIseq",   mat = load_score_mat(quant_csv, FALSE), cov = 20.3),
  list(name = "ESTIMATE",    mat = load_score_mat(est_csv, FALSE), cov = NA_real_)
)
all_dec <- list()
for (dm in deconv_mats) {
  all_dec[[paste0(dm$name, "_1500")]] <- run_deconv_group(dm$mat, m21, "Group_1500", "Low_CP", "High_CP", dm$name, dm$cov)
  all_dec[[paste0(dm$name, "_7800")]] <- run_deconv_group(dm$mat, m21, "Group_7800", "EBV_low_7800", "EBV_high_7800", dm$name, dm$cov)
}
deconv_n21_df <- do.call(rbind, all_dec)
write.csv(deconv_n21_df, file.path(tab_dir, "SuppTable_MultiMethod_Deconv_n21.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. Unsupervised PCA, PERMANOVA & betadisper audit (n=21 under ~1500 & 7800)
# ------------------------------------------------------------------------------
cat("[8/8] Computing PCA, PERMANOVA, betadisper & gene-LM22 correlations (n=21)...\n")
mat_pca <- t(rlog21[apply(rlog21, 1, var) > 0, m21$sample])
pca_res <- prcomp(mat_pca, center = TRUE, scale. = TRUE)
ve <- 100 * (pca_res$sdev^2) / sum(pca_res$sdev^2)
pca_df <- data.frame(
  sample = m21$sample,
  Group_1500 = m21$Group_1500,
  Group_7800 = m21$Group_7800,
  log10_ebv_bound = m21$log10_ebv_bound,
  AJCC_Stage = m21$AJCC_Stage,
  BOR = m21$BOR,
  CartridgeID = m21$CartridgeID,
  ESTIMATE_Purity = m21$ESTIMATE_Purity,
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  PC3 = pca_res$x[, 3],
  stringsAsFactors = FALSE
)
write.csv(pca_df, file.path(tab_dir, "pca_n21_full.csv"), row.names = FALSE)

run_perm_disp <- function(X, grp, seed = 42, nperm = 9999) {
  set.seed(seed)
  D2 <- as.matrix(dist(X, method = "euclidean"))^2
  n <- length(grp)
  sst <- sum(D2) / (2 * n)
  calc_f <- function(g) {
    ssw <- sum(sapply(unique(g), function(gv) {
      idx <- which(g == gv)
      sum(D2[idx, idx]) / (2 * length(idx))
    }))
    ssb <- sst - ssw
    c(F = (ssb / (length(unique(g)) - 1)) / (ssw / (n - length(unique(g)))), R2 = ssb / sst)
  }
  obs <- calc_f(grp)
  pf <- replicate(nperm, calc_f(sample(grp))["F"])
  perm_p <- (1 + sum(pf >= obs["F"])) / (nperm + 1)

  # betadisper (centroid distance)
  dists <- numeric(n)
  for (gv in unique(grp)) {
    idx <- which(grp == gv)
    cent <- colMeans(X[idx, , drop = FALSE])
    dists[idx] <- sqrt(rowSums((X[idx, , drop = FALSE] - matrix(cent, nrow=length(idx), ncol=ncol(X), byrow=TRUE))^2))
  }
  f_disp <- function(d_vec, g) {
    gm <- mean(d_vec)
    ssb <- sum(sapply(unique(g), function(gv) sum(g == gv) * (mean(d_vec[g == gv]) - gm)^2))
    ssw <- sum(sapply(unique(g), function(gv) sum((d_vec[g == gv] - mean(d_vec[g == gv]))^2)))
    (ssb / (length(unique(g)) - 1)) / (ssw / (n - length(unique(g))))
  }
  odf <- f_disp(dists, grp)
  dpf <- replicate(nperm, f_disp(dists, sample(grp)))
  disp_p <- (1 + sum(dpf >= odf)) / (nperm + 1)
  means <- sapply(sort(unique(as.character(grp))), function(gv) mean(dists[grp == gv]))
  list(R2 = unname(obs["R2"]), F = unname(obs["F"]), p = perm_p, disp_F = odf, disp_p = disp_p, means = means)
}

pd_1500 <- run_perm_disp(mat_pca, as.character(m21$Group_1500))
pd_7800 <- run_perm_disp(mat_pca, as.character(m21$Group_7800))
pd_s4c  <- run_perm_disp(mat_pca, as.character(m21$Stage4C))
pd_bor  <- run_perm_disp(mat_pca, as.character(m21$BOR_Bin))

pc1_cor <- cor.test(m21$log10_ebv_bound, pca_df$PC1, method = "spearman", exact = FALSE)
pc2_cor <- cor.test(m21$log10_ebv_bound, pca_df$PC2, method = "spearman", exact = FALSE)
ord_audit <- data.frame(
  Test = c("PCA_PC1_var_pct", "PCA_PC2_var_pct", "PC1_vs_log10EBV", "PC2_vs_log10EBV",
           "PERMANOVA_Group_1500", "PERMANOVA_Group_7800", "PERMANOVA_Stage4C", "PERMANOVA_BOR"),
  Stat_R2_or_rho = c(round(ve[1], 2), round(ve[2], 2), round(unname(pc1_cor$estimate), 3), round(unname(pc2_cor$estimate), 3),
                     round(pd_1500$R2, 4), round(pd_7800$R2, 4), round(pd_s4c$R2, 4), round(pd_bor$R2, 4)),
  F_stat = c(NA, NA, NA, NA, round(pd_1500$F, 3), round(pd_7800$F, 3), round(pd_s4c$F, 3), round(pd_bor$F, 3)),
  p_value = c(NA, NA, pc1_cor$p.value, pc2_cor$p.value, pd_1500$p, pd_7800$p, pd_s4c$p, pd_bor$p),
  Betadisper_F = c(NA, NA, NA, NA, round(pd_1500$disp_F, 3), round(pd_7800$disp_F, 3), round(pd_s4c$disp_F, 3), round(pd_bor$disp_F, 3)),
  Betadisper_p = c(NA, NA, NA, NA, pd_1500$disp_p, pd_7800$disp_p, pd_s4c$disp_p, pd_bor$disp_p),
  Centroid_Means = c("", "", "", "",
                     paste(names(pd_1500$means), sprintf("%.2f", pd_1500$means), collapse="; "),
                     paste(names(pd_7800$means), sprintf("%.2f", pd_7800$means), collapse="; "),
                     paste(names(pd_s4c$means), sprintf("%.2f", pd_s4c$means), collapse="; "),
                     paste(names(pd_bor$means), sprintf("%.2f", pd_bor$means), collapse="; ")),
  stringsAsFactors = FALSE
)
write.csv(ord_audit, file.path(tab_dir, "pca_permanova_audit.csv"), row.names = FALSE)
print(ord_audit)

# Recompute exact gene-LM22 Spearman correlation family size on n=21 (24 headline genes x 22 LM22 OR existing v7 matrix)
cib21_mat <- t(cib_raw[m21$sample, 1:22])
gc_rows <- list()
for (ct in rownames(cib21_mat)) {
  for (g in headline_genes) {
    cr <- suppressWarnings(cor.test(as.numeric(cib21_mat[ct, ]), as.numeric(rlog21[g, m21$sample]), method = "spearman", exact = FALSE))
    gc_rows[[length(gc_rows) + 1]] <- data.frame(LM22_Cell = ct, Gene = g, rho = unname(cr$estimate), p = cr$p.value, stringsAsFactors = FALSE)
  }
}
gc_df <- do.call(rbind, gc_rows)
gc_df$BH_q_528 <- p.adjust(gc_df$p, method = "BH")
write.csv(gc_df, file.path(tab_dir, "gene_lm22_spearman_n21_m528.csv"), row.names = FALSE)
cat(sprintf("  Gene-LM22 Spearman family (24x22=%d tests): %d pairs at BH q<0.05\n", nrow(gc_df), sum(gc_df$BH_q_528 < 0.05, na.rm=TRUE)))

cat("DONE.\n")
