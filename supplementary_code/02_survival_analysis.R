# Script 02: Survival analysis in GSE102349 (Cox models and survival curves).

args_cli <- commandArgs(trailingOnly = TRUE)
base_out <- if (length(args_cli) >= 1 && nzchar(args_cli[1])) args_cli[1] else Sys.getenv("BASE_DIR", unset = ".")
base_out <- normalizePath(base_out, mustWork = TRUE)
extra_lib <- Sys.getenv("R_LIBS_USER", unset = "")
if (nzchar(extra_lib)) .libPaths(c(strsplit(extra_lib, .Platform$path.sep)[[1]], .libPaths()))

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
  library(patchwork)
})

in_dir   <- file.path(base_out, "inputs")
tab_dir  <- file.path(base_out, "tables")
fig_dir  <- file.path(base_out, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

surv_csv <- file.path(in_dir, "Figure7_survival_input.csv")
surv_df <- read.csv(surv_csv, check.names = FALSE, stringsAsFactors = FALSE)
genes17 <- setdiff(colnames(surv_df), c("description", "time", "event_code"))

cat(sprintf("GSE102349 loaded: n=%d, events=%d, genes=%d\n", nrow(surv_df), sum(surv_df$event_code == 1), length(genes17)))

rows <- lapply(genes17, function(g) {
  raw_x <- as.numeric(surv_df[[g]])
  log_x <- log2(raw_x + 1)
  z_x   <- as.numeric(scale(log_x))
  med_log <- median(log_x, na.rm = TRUE)
  med_raw <- median(raw_x, na.rm = TRUE)

  fit_z   <- coxph(Surv(time, event_code) ~ z_x, data = surv_df)
  sz      <- summary(fit_z)
  ph_z    <- cox.zph(fit_z)$table[1, "p"]

  fit_log <- coxph(Surv(time, event_code) ~ log_x, data = surv_df)
  sl      <- summary(fit_log)

  fit_raw <- coxph(Surv(time, event_code) ~ raw_x, data = surv_df)
  sr      <- summary(fit_raw)

  grp <- factor(ifelse(log_x >= med_log, "High", "Low"), levels = c("Low", "High"))
  lr  <- survdiff(Surv(time, event_code) ~ grp, data = surv_df)
  lr_p <- 1 - pchisq(lr$chisq, df = 1)

  data.frame(
    Gene = g,
    n = nrow(surv_df),
    Events = sum(surv_df$event_code == 1),
    Median_raw_FPKM = round(med_raw, 3),
    Median_log2_FPKM1 = round(med_log, 3),
    Beta_per_SD = round(sz$coefficients[1, "coef"], 3),
    SE_per_SD = round(sz$coefficients[1, "se(coef)"], 3),
    HR_per_SD = round(sz$coefficients[1, "exp(coef)"], 3),
    CI_low_SD = round(sz$conf.int[1, "lower .95"], 3),
    CI_high_SD = round(sz$conf.int[1, "upper .95"], 3),
    Cox_p_SD = sz$coefficients[1, "Pr(>|z|)"],
    PH_p_SD = round(ph_z, 3),
    HR_per_log2_unit = round(sl$coefficients[1, "exp(coef)"], 3),
    Legacy_HR_raw_unit = round(sr$coefficients[1, "exp(coef)"], 4),
    Median_Logrank_p = lr_p,
    stringsAsFactors = FALSE
  )
})

cox_tbl <- do.call(rbind, rows)
cox_tbl$BH_q_SD <- p.adjust(cox_tbl$Cox_p_SD, method = "BH")
cox_tbl$BH_q_Logrank <- p.adjust(cox_tbl$Median_Logrank_p, method = "BH")
cox_tbl$Result_SD <- ifelse(cox_tbl$BH_q_SD < 0.05, "FDR significant",
                     ifelse(cox_tbl$Cox_p_SD < 0.05, "Nominal only", "Not significant"))
cox_tbl <- cox_tbl[order(cox_tbl$Cox_p_SD), ]
write.csv(cox_tbl, file.path(tab_dir, "SuppTable_S3_GSE102349_Cox_log2_zscore.csv"), row.names = FALSE)
print(cox_tbl[, c("Gene", "Median_log2_FPKM1", "Beta_per_SD", "HR_per_SD", "CI_low_SD", "CI_high_SD", "Cox_p_SD", "BH_q_SD", "Median_Logrank_p", "Result_SD")])

# Generate clean Supplementary Figure S6: 6 panels (top 4 nominal/borderline + core S100A8 & S100A9)
# with risk tables, HR per SD, Cox p, BH q, and log-rank p displayed cleanly.
top4 <- head(cox_tbl$Gene, 4)
plot_genes <- unique(c(top4, "S100A8", "S100A9"))
if (length(plot_genes) > 6) plot_genes <- plot_genes[1:6]

make_km_panel <- function(g) {
  row_g <- cox_tbl[cox_tbl$Gene == g, ]
  log_x <- log2(as.numeric(surv_df[[g]]) + 1)
  med_x <- median(log_x, na.rm = TRUE)
  dfp <- data.frame(
    time = surv_df$time,
    event_code = surv_df$event_code,
    Group = factor(ifelse(log_x >= med_x, "High (>= median)", "Low (< median)"),
                   levels = c("Low (< median)", "High (>= median)"))
  )
  fit <- surv_fit(Surv(time, event_code) ~ Group, data = dfp)
  ann <- sprintf("Cox HR/SD = %.2f (%.2f-%.2f)\nCox p = %.3f, BH q = %.3f\nLog-rank p = %.3f",
                 row_g$HR_per_SD, row_g$CI_low_SD, row_g$CI_high_SD,
                 row_g$Cox_p_SD, row_g$BH_q_SD, row_g$Median_Logrank_p)
  gs <- ggsurvplot(
    fit, data = dfp,
    palette = c("#2C7FB8", "#D95F02"),
    conf.int = TRUE, conf.int.alpha = 0.14,
    risk.table = TRUE, risk.table.height = 0.28,
    risk.table.y.text = TRUE, risk.table.fontsize = 2.9,
    tables.theme = theme_cleantable(),
    legend = "top", legend.title = "", legend.labs = c("Low", "High"),
    xlab = "Time (months)", ylab = "PFS probability",
    title = sprintf("%s  (median log2[FPKM+1] = %.2f)", g, row_g$Median_log2_FPKM1),
    ggtheme = theme_classic(base_size = 10) +
      theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0),
            legend.position = "top")
  )
  gs$plot <- gs$plot +
    annotate("text", x = max(dfp$time, na.rm = TRUE) * 0.03, y = 0.10,
             label = ann, hjust = 0, vjust = 0, size = 2.85,
             color = "#222222") +
    coord_cartesian(ylim = c(0, 1.02))
  gs$table <- gs$table +
    theme(plot.title = element_text(size = 8.5, face = "plain"),
          axis.text.x = element_blank(), axis.ticks.x = element_blank())
  wrap_plots(gs$plot, gs$table, ncol = 1, heights = c(3, 1.15))
}

km_list <- lapply(plot_genes, make_km_panel)
p_all <- wrap_plots(km_list, ncol = 3) +
  plot_annotation(
    title = "GSE102349 Progression-Free Survival (n = 88, 16 events): Log2(FPKM+1) / z-Score Cox Audit",
    subtitle = "Exploratory only (n = 88, only 16 PFS events; lacks plasma EBV DNA and ICB data). 4 of 17 pass Cox BH q < 0.05 (HR/SD < 1); S100A8/A9 are null.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.5, hjust = 0.5),
      plot.subtitle = element_text(size = 9.5, color = "#444444", hjust = 0.5)
    )
  )

ggsave(file.path(fig_dir, "SuppFig_S2_GSE102349_Survival_KM.png"), p_all, width = 13.5, height = 8.4, dpi = 300)
cat("Saved SuppFig_S2_GSE102349_Survival_KM.png\n")
