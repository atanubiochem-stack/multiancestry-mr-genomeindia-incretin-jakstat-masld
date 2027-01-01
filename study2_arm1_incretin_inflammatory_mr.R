#!/usr/bin/env Rscript
# ==============================================================================
# Study 2 — Arm 1 (EUR Discovery, SAS Replication, MASLD & Erythrocytic QC):
# Multi-Ancestry Cis-Mendelian Randomisation & Bayesian Colocalisation
#
# Targets (GRCh38 +/- 100 kb cis-window):
#   Incretin / Metabolic:    GLP1R, GIPR, SLC5A2
#   Inflammatory / JAK-STAT: IL6R, TYK2, JAK2
#   Hepatic / MASLD:         HSD17B13, PNPLA3
#   Erythrocytic Controls:   TMPRSS6, HFE, G6PD (HbA1c confounding sensitivity)
#
# Methods:
#   - Two-sample cis-MR (TwoSampleMR) with 1000G Phase 3 EUR & SAS local PLINK LD
#     clumping at r2 < 0.001 (independent IVW / Wald ratio)
#   - LD-matrix-adjusted cis-MR (MendelianRandomization::mr_ivw, correl = TRUE)
#     at r2 < 0.10, MR-Egger & Weighted Median sensitivity (>=3 SNPs)
#   - Steiger directionality filtering & EAF backfill for missing-AF outcomes
#   - HbA1c erythrocytic sensitivity (filter_erythrocytic_hba1c_confounders &
#     run_hba1c_erythrocytic_sensitivity: All-HbA1c vs Glycemic-Pure across
#     MCH/MCV/RBC + TMPRSS6/HFE positive-erythrocytic control checks)
#   - Allele-aligned Bayesian colocalisation (coloc::coloc.abf) + 95% CS size
#   - Arm 1B South Asian replication & Cochran's Q EUR-vs-SAS heterogeneity
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(TwoSampleMR)
  library(MendelianRandomization)
  library(coloc)
  library(ieugwasr)
  library(genetics.binaRies)
  library(ggplot2)
})

# --- 0. Global configuration ---------------------------------------------------
DATA_DIR <- "data/study2/gwas"
OUT_DIR  <- "results/study2_arm1"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PLINK_BIN <- genetics.binaRies::get_plink_binary()
LD_BFILE  <- list(EUR = "data/ld_ref/EUR", SAS = "data/ld_ref/SAS")

CIS_WINDOW_BP <- 100000L
P_THRESH      <- 5e-8
R2_STRICT     <- 0.001
R2_CORR       <- 0.10

# --- 1. Canonical GRCh38 target & sensitivity loci ----------------------------
GENE_LOCI <- list(
  # Incretin / Metabolic
  GLP1R    = list(chr = "6",  start = 39048562L,  end = 39091303L,  class = "Incretin/Metabolic"),
  GIPR     = list(chr = "19", start = 45668187L,  end = 45683724L,  class = "Incretin/Metabolic"),
  SLC5A2   = list(chr = "16", start = 31482535L,  end = 31490770L,  class = "Incretin/Metabolic"),
  # Inflammatory / JAK-STAT
  IL6R     = list(chr = "1",  start = 154405193L, end = 154469450L, class = "Inflammatory/JAK-STAT"),
  TYK2     = list(chr = "19", start = 10350528L,  end = 10380608L,  class = "Inflammatory/JAK-STAT"),
  JAK2     = list(chr = "9",  start = 4985033L,   end = 5129948L,   class = "Inflammatory/JAK-STAT"),
  # Hepatic / MASLD
  HSD17B13 = list(chr = "4",  start = 87301953L,  end = 87322948L,  class = "Hepatic/MASLD"),
  PNPLA3   = list(chr = "22", start = 43923761L,  end = 43964488L,  class = "Hepatic/MASLD")
)

ERYTHROCYTIC_LOCI <- list(
  TMPRSS6 = list(chr = "22", start = 37065005L,  end = 37110890L,  sentinel = "rs855791"),
  HFE     = list(chr = "6",  start = 26087226L,  end = 26098343L,  sentinel = "rs1800562"),
  G6PD    = list(chr = "X",  start = 154517825L, end = 154547584L, sentinel = "rs5030868")
)

# --- 2. Exposure & outcome registry ------------------------------------------
# mimic_sign: +1 if +1 unit of exposure mimics therapeutic agonism/inhibition,
#             -1 if therapeutic drug lowers the biomarker (e.g. HbA1c, Platelets, ALT)
EXPOSURES <- list(
  EUR = list(
    GLP1R    = list(trait = "HbA1c (GLP1R cis)",       file = "EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",     N = 400825, type = "quant", mimic_sign = -1, unit = "per 1-SD lower HbA1c"),
    GIPR     = list(trait = "HbA1c (GIPR cis)",        file = "EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",     N = 400825, type = "quant", mimic_sign = -1, unit = "per 1-SD lower HbA1c"),
    SLC5A2   = list(trait = "HbA1c (SLC5A2 cis)",      file = "EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",     N = 400825, type = "quant", mimic_sign = -1, unit = "per 1-SD lower HbA1c"),
    IL6R     = list(trait = "sIL-6R pQTL (IL6R cis)",  file = "EUR_IL6R_UKBPPP_GRCh38.tsv.gz",       N = 33413,  type = "quant", mimic_sign = +1, unit = "per 1-SD higher sIL-6R (blockade)"),
    TYK2     = list(trait = "WBC (TYK2 cis)",          file = "EUR_WBC_PanUKBB_GRCh38.tsv.gz",       N = 407990, type = "quant", mimic_sign = +1, unit = "per 1-SD higher WBC (TYK2 inhibition)"),
    JAK2     = list(trait = "Platelets (JAK2 cis)",    file = "EUR_Platelets_PanUKBB_GRCh38.tsv.gz", N = 407992, type = "quant", mimic_sign = -1, unit = "per 1-SD lower Platelets (JAK2 inhibition)"),
    HSD17B13 = list(trait = "ALT (HSD17B13 cis)",      file = "EUR_ALT_PanUKBB_GRCh38.tsv.gz",       N = 400822, type = "quant", mimic_sign = -1, unit = "per 1-SD lower ALT (HSD17B13 inhibition)"),
    PNPLA3   = list(trait = "ALT (PNPLA3 cis)",        file = "EUR_ALT_PanUKBB_GRCh38.tsv.gz",       N = 400822, type = "quant", mimic_sign = -1, unit = "per 1-SD lower ALT (PNPLA3 inhibition)")
  ),
  SAS_DENOVO = list(
    IL6R = list(trait = "sIL-6R pQTL (IL6R cis)", file = "SAS_IL6R_UKBPPP_GRCh38.tsv.gz", N = 891, type = "quant", mimic_sign = +1, unit = "per 1-SD higher sIL-6R (blockade)")
  )
)

# Prefer GIANT-UKB Yengo BMI when present; fall back seamlessly to Pan-UKBB EUR BMI
eur_bmi_file <- if (file.exists(file.path(DATA_DIR, "EUR_BMI_Yengo2018_GRCh38.tsv.gz"))) {
  list(file = "EUR_BMI_Yengo2018_GRCh38.tsv.gz", N = 681275)
} else {
  list(file = "EUR_BMI_PanUKBB_GRCh38.tsv.gz", N = 419163)
}
eur_crp_file <- if (file.exists(file.path(DATA_DIR, "EUR_CRP_Said2022_GRCh38.tsv.gz"))) {
  list(file = "EUR_CRP_Said2022_GRCh38.tsv.gz", N = 575531)
} else {
  list(file = "EUR_CRP_PanUKBB_GRCh38.tsv.gz", N = 400094)
}

OUTCOMES <- list(
  EUR = list(
    CAD       = list(file = "EUR_CAD_Aragam2022_GRCh38.tsv.gz",       type = "cc",    ncase = 181522, nctrl = 984168,  N = 1165690, label = "Coronary Artery Disease"),
    HF        = list(file = "EUR_HF_HERMES_GRCh38.tsv.gz",            type = "cc",    ncase = 47309,  nctrl = 930014,  N = 977323,  label = "Heart Failure"),
    Stroke    = list(file = "EUR_Stroke_GIGASTROKE_GRCh38.tsv.gz",    type = "cc",    ncase = 62100,  nctrl = 1234808, N = 1296908, label = "Ischaemic Stroke"),
    T2D       = list(file = "EUR_T2D_FinnGenR13_GRCh38.tsv.gz",       type = "cc",    ncase = 89727,  nctrl = 396292,  N = 486019,  label = "Type 2 Diabetes"),
    CKD       = list(file = "EUR_CKD_Wuttke2019_GRCh38.tsv.gz",       type = "cc",    ncase = 64164,  nctrl = 561055,  N = 625219,  label = "Chronic Kidney Disease"),
    MASLD     = list(file = "EUR_MASLD_FinnGenR13_GRCh38.tsv.gz",     type = "cc",    ncase = 3943,   nctrl = 496243,  N = 500186,  label = "MASLD / Steatotic Liver Disease"),
    ALT       = list(file = "EUR_ALT_PanUKBB_GRCh38.tsv.gz",          type = "quant", ncase = NA,     nctrl = NA,      N = 400822,  label = "Alanine Aminotransferase (ALT)"),
    BMI       = list(file = eur_bmi_file$file,                        type = "quant", ncase = NA,     nctrl = NA,      N = eur_bmi_file$N, label = "Body Mass Index"),
    RA        = list(file = "EUR_RA_Ishigaki2022_GRCh38.tsv.gz",      type = "cc",    ncase = 22350,  nctrl = 74823,   N = 97173,   label = "Rheumatoid Arthritis"),
    CRP       = list(file = eur_crp_file$file,                        type = "quant", ncase = NA,     nctrl = NA,      N = eur_crp_file$N, label = "C-Reactive Protein"),
    TB        = list(file = "EUR_TB_FinnGenR13_GRCh38.tsv.gz",        type = "cc",    ncase = 3084,   nctrl = 497102,  N = 500186,  label = "Tuberculosis"),
    Pneumonia = list(file = "EUR_Pneumonia_FinnGenR13_GRCh38.tsv.gz", type = "cc",    ncase = 84364,  nctrl = 415822,  N = 500186,  label = "Pneumonia")
  ),
  SAS = list(
    CAD       = list(file = "SAS_PanUKBB_CAD_GRCh38.tsv.gz",       type = "cc",    ncase = 1028, nctrl = 7496, N = 8524, label = "Coronary Artery Disease"),
    HF        = list(file = "SAS_PanUKBB_HF_GRCh38.tsv.gz",        type = "cc",    ncase = 245,  nctrl = 8588, N = 8833, label = "Heart Failure"),
    Stroke    = list(file = "SAS_PanUKBB_Stroke_GRCh38.tsv.gz",    type = "cc",    ncase = 80,   nctrl = 8796, N = 8876, label = "Ischaemic Stroke"),
    T2D       = list(file = "SAS_PanUKBB_T2D_GRCh38.tsv.gz",       type = "cc",    ncase = 1664, nctrl = 7181, N = 8845, label = "Type 2 Diabetes"),
    CKD       = list(file = "SAS_PanUKBB_CKD_GRCh38.tsv.gz",       type = "cc",    ncase = 256,  nctrl = 8354, N = 8610, label = "Chronic Kidney Disease"),
    MASLD     = list(file = "SAS_PanUKBB_MASLD_GRCh38.tsv.gz",     type = "cc",    ncase = 77,   nctrl = 8605, N = 8682, label = "MASLD / Steatotic Liver Disease"),
    ALT       = list(file = "SAS_PanUKBB_ALT_GRCh38.tsv.gz",       type = "quant", ncase = NA,   nctrl = NA,   N = 8407, label = "Alanine Aminotransferase (ALT)"),
    BMI       = list(file = "SAS_PanUKBB_BMI_GRCh38.tsv.gz",       type = "quant", ncase = NA,   nctrl = NA,   N = 8646, label = "Body Mass Index"),
    RA        = list(file = "SAS_PanUKBB_RA_GRCh38.tsv.gz",        type = "cc",    ncase = 157,  nctrl = 7816, N = 7973, label = "Rheumatoid Arthritis"),
    CRP       = list(file = "SAS_PanUKBB_CRP_GRCh38.tsv.gz",       type = "quant", ncase = NA,   nctrl = NA,   N = 8397, label = "C-Reactive Protein"),
    HbA1c     = list(file = "SAS_PanUKBB_HbA1c_GRCh38.tsv.gz",     type = "quant", ncase = NA,   nctrl = NA,   N = 8329, label = "HbA1c"),
    WBC       = list(file = "SAS_PanUKBB_WBC_GRCh38.tsv.gz",       type = "quant", ncase = NA,   nctrl = NA,   N = 8532, label = "White Blood Cell Count"),
    Platelets = list(file = "SAS_PanUKBB_Platelets_GRCh38.tsv.gz", type = "quant", ncase = NA,   nctrl = NA,   N = 8532, label = "Platelet Count")
  )
)

# All 8 targets include MASLD (+ ALT liver-injury biomarker)
TARGET_OUTCOMES <- list(
  GLP1R    = c("CAD", "HF", "Stroke", "T2D", "CKD", "MASLD", "ALT", "BMI"),
  GIPR     = c("CAD", "HF", "Stroke", "T2D", "CKD", "MASLD", "ALT", "BMI"),
  SLC5A2   = c("CAD", "HF", "Stroke", "T2D", "CKD", "MASLD", "ALT", "BMI"),
  IL6R     = c("CRP", "RA", "CAD", "HF", "Stroke", "T2D", "MASLD", "ALT", "Pneumonia", "TB"),
  TYK2     = c("RA", "CRP", "CAD", "T2D", "Stroke", "MASLD", "ALT", "Pneumonia", "TB"),
  JAK2     = c("RA", "CRP", "CAD", "T2D", "Stroke", "MASLD", "ALT", "Pneumonia", "TB"),
  HSD17B13 = c("MASLD", "T2D", "CAD", "HF", "Stroke", "CKD", "BMI"),
  PNPLA3   = c("MASLD", "T2D", "CAD", "HF", "Stroke", "CKD", "BMI")
)

# --- 3. Helper functions -----------------------------------------------------
read_cis_gwas <- function(filename, locus) {
  fpath <- file.path(DATA_DIR, filename)
  if (!file.exists(fpath)) return(NULL)
  dt <- fread(fpath, na.strings = c("NA", "NaN", "", "."))
  dt[, chr := as.character(chr)]
  dt[chr %in% c("23", "x"), chr := "X"]
  dt[, effect_allele := toupper(as.character(effect_allele))]
  dt[, other_allele  := toupper(as.character(other_allele))]
  dt[, eaf  := suppressWarnings(as.numeric(eaf))]
  dt[, beta := suppressWarnings(as.numeric(beta))]
  dt[, se   := suppressWarnings(as.numeric(se))]
  dt[, pval := suppressWarnings(as.numeric(pval))]
  dt <- dt[chr == locus$chr &
             pos_grch38 >= (locus$start - CIS_WINDOW_BP) &
             pos_grch38 <= (locus$end + CIS_WINDOW_BP) &
             !is.na(beta) & !is.na(se) & se > 0 & !is.na(pval) &
             grepl("^rs[0-9]+", rsid)]
  dt <- dt[order(pval)][!duplicated(rsid)]
  dt
}

backfill_eaf <- function(dt, ref_dt) {
  if (is.null(dt) || nrow(dt) == 0 || is.null(ref_dt) || nrow(ref_dt) == 0) return(dt)
  miss_idx <- which(is.na(dt$eaf) | dt$eaf <= 0 | dt$eaf >= 1)
  if (length(miss_idx) == 0) return(dt)
  ref_map <- ref_dt[!is.na(eaf) & eaf > 0 & eaf < 1, .(chr, pos_grch38, ref_ea = effect_allele, ref_oa = other_allele, ref_eaf = eaf)]
  ref_map <- ref_map[!duplicated(paste(chr, pos_grch38, ref_ea, ref_oa, sep = ":"))]
  sub <- dt[miss_idx, .(row_id = miss_idx, chr, pos_grch38, effect_allele, other_allele)]
  m <- merge(sub, ref_map, by = c("chr", "pos_grch38"), all.x = TRUE, allow.cartesian = TRUE)
  m[, aligned_eaf := fifelse(effect_allele == ref_ea & other_allele == ref_oa, ref_eaf,
                     fifelse(effect_allele == ref_oa & other_allele == ref_ea, 1 - ref_eaf, NA_real_))]
  m <- m[!is.na(aligned_eaf)][!duplicated(row_id)]
  if (nrow(m) > 0) dt[m$row_id, eaf := m$aligned_eaf]
  dt
}

safe_ld_clump <- function(cis_dt, r2_thresh, bfile, exp_id) {
  sig <- cis_dt[pval <= P_THRESH]
  # Exclude ambiguous palindromic SNPs with intermediate MAF so strict clumping selects reliable non-ambiguous tags
  is_pal <- ((sig$effect_allele %in% c("A", "T") & sig$other_allele %in% c("A", "T")) |
             (sig$effect_allele %in% c("C", "G") & sig$other_allele %in% c("C", "G")))
  is_amb <- is_pal & (is.na(sig$eaf) | abs(sig$eaf - 0.50) <= 0.10)
  sig <- sig[!is_amb]
  if (nrow(sig) == 0) return(NULL)
  inp <- tibble(rsid = sig$rsid, pval = sig$pval, id = exp_id)
  clumped <- suppressMessages(suppressWarnings(tryCatch(
    ieugwasr::ld_clump(
      dat = inp,
      clump_kb = 10000,
      clump_r2 = r2_thresh,
      clump_p = 1,
      plink_bin = PLINK_BIN,
      bfile = bfile
    ),
    error = function(e) NULL
  )))
  if (is.null(clumped) || nrow(clumped) == 0) return(NULL)
  sig[rsid %in% clumped$rsid]
}

precompute_raw_ld <- function(exp_sel, bfile) {
  if (is.null(exp_sel) || nrow(exp_sel) < 2) return(NULL)
  suppressMessages(suppressWarnings(tryCatch(
    ieugwasr::ld_matrix(variants = exp_sel$rsid, plink_bin = PLINK_BIN, bfile = bfile, with_alleles = TRUE),
    error = function(e) NULL
  )))
}

signed_ld_matrix <- function(dat_harm, bfile, cached_raw_mat = NULL) {
  snps <- dat_harm$SNP
  if (length(snps) < 2) return(NULL)
  raw_mat <- if (!is.null(cached_raw_mat)) cached_raw_mat else suppressMessages(suppressWarnings(tryCatch(
    ieugwasr::ld_matrix(variants = snps, plink_bin = PLINK_BIN, bfile = bfile, with_alleles = TRUE),
    error = function(e) NULL
  )))
  if (is.null(raw_mat) || nrow(raw_mat) < 2) return(NULL)
  cn <- colnames(raw_mat)
  parsed <- strsplit(cn, "_")
  mat_rs <- vapply(parsed, `[`, "", 1)
  mat_a1 <- vapply(parsed, `[`, "", 2)
  mat_a2 <- vapply(parsed, `[`, "", 3)

  keep_snps <- intersect(snps, mat_rs)
  if (length(keep_snps) < 2) return(NULL)
  sub_idx <- match(keep_snps, mat_rs)
  ld <- raw_mat[sub_idx, sub_idx, drop = FALSE]
  rownames(ld) <- keep_snps
  colnames(ld) <- keep_snps

  dat_sub <- dat_harm[match(keep_snps, dat_harm$SNP), ]
  flip_sign <- ifelse(
    toupper(dat_sub$effect_allele.exposure) == toupper(mat_a1[sub_idx]), 1,
    ifelse(toupper(dat_sub$effect_allele.exposure) == toupper(mat_a2[sub_idx]), -1, NA_real_)
  )
  valid <- !is.na(flip_sign)
  if (sum(valid) < 2) return(NULL)
  flip_sign <- flip_sign[valid]
  ld <- ld[valid, valid, drop = FALSE]
  ld <- sweep(sweep(ld, 1, flip_sign, "*"), 2, flip_sign, "*")
  diag(ld) <- 1
  ld <- (ld + t(ld)) / 2
  list(ld = ld, dat = dat_sub[valid, ])
}

run_mr_suite <- function(exp_sel, out_dt, exp_meta, out_meta, gene, gene_class, outcome_name, ancestry, source_mode, bfile, ld_label, cached_raw_mat = NULL) {
  if (is.null(exp_sel) || nrow(exp_sel) == 0 || is.null(out_dt) || nrow(out_dt) == 0) return(NULL)

  exp_fmt <- TwoSampleMR::format_data(
    as.data.frame(exp_sel),
    type = "exposure",
    snp_col = "rsid", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", pval_col = "pval"
  )
  exp_fmt$exposure <- paste0(gene, " (", exp_meta$trait, ")")
  exp_fmt$samplesize.exposure <- exp_meta$N

  out_fmt <- TwoSampleMR::format_data(
    as.data.frame(out_dt),
    type = "outcome",
    snp_col = "rsid", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", pval_col = "pval"
  )
  out_fmt$outcome <- outcome_name
  out_fmt$samplesize.outcome <- out_meta$N
  if (out_meta$type == "cc") {
    out_fmt$ncase.outcome <- out_meta$ncase
    out_fmt$ncontrol.outcome <- out_meta$nctrl
    out_fmt$prevalence.outcome <- out_meta$ncase / out_meta$N
    out_fmt$units.outcome <- "log odds"
  }

  dat <- suppressMessages(suppressWarnings(TwoSampleMR::harmonise_data(exp_fmt, out_fmt, action = 2)))
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) == 0) return(NULL)

  dat$F_stat <- (dat$beta.exposure / dat$se.exposure)^2
  mean_F <- mean(dat$F_stat, na.rm = TRUE)
  min_F  <- min(dat$F_stat, na.rm = TRUE)

  steiger <- suppressMessages(suppressWarnings(tryCatch(
    TwoSampleMR::steiger_filtering(dat),
    error = function(e) NULL
  )))
  steiger_pass_pct <- if (!is.null(steiger) && "steiger_dir" %in% names(steiger)) {
    100 * mean(steiger$steiger_dir, na.rm = TRUE)
  } else {
    NA_real_
  }
  steiger_max_p <- if (!is.null(steiger) && "steiger_pval" %in% names(steiger)) {
    suppressWarnings(max(steiger$steiger_pval, na.rm = TRUE))
  } else {
    NA_real_
  }

  ms <- exp_meta$mimic_sign
  rows <- list()

  if (ld_label == "r2_0.001") {
    methods_use <- if (nrow(dat) == 1) c("mr_wald_ratio") else c("mr_ivw")
    if (nrow(dat) >= 3) methods_use <- c(methods_use, "mr_weighted_median", "mr_egger_regression")
    res <- suppressMessages(suppressWarnings(TwoSampleMR::mr(dat, method_list = methods_use)))
    het <- if (nrow(dat) >= 2) suppressMessages(suppressWarnings(TwoSampleMR::mr_heterogeneity(dat, method_list = "mr_ivw"))) else NULL
    plt <- if (nrow(dat) >= 3) suppressMessages(suppressWarnings(TwoSampleMR::mr_pleiotropy_test(dat))) else NULL
    q_pval <- if (!is.null(het) && nrow(het) > 0) het$Q_pval[1] else NA_real_
    egger_int_p <- if (!is.null(plt) && nrow(plt) > 0) plt$pval[1] else NA_real_

    for (k in seq_len(nrow(res))) {
      b_raw <- res$b[k]
      se_v  <- res$se[k]
      b_mim <- b_raw * ms
      rows[[length(rows) + 1]] <- tibble(
        target = gene, target_class = gene_class, ancestry = ancestry,
        source_mode = source_mode, ld_setting = ld_label,
        exposure = exp_meta$trait, mimic_unit = exp_meta$unit,
        outcome = outcome_name, outcome_label = out_meta$label, outcome_type = out_meta$type,
        method = res$method[k], nsnp = res$nsnp[k],
        mean_F = mean_F, min_F = min_F,
        beta_raw = b_raw, beta_mimic = b_mim, se = se_v, pval = res$pval[k],
        effect_mimic = if (out_meta$type == "cc") exp(b_mim) else b_mim,
        ci_lower = if (out_meta$type == "cc") exp(b_mim - 1.96 * se_v) else (b_mim - 1.96 * se_v),
        ci_upper = if (out_meta$type == "cc") exp(b_mim + 1.96 * se_v) else (b_mim + 1.96 * se_v),
        q_pval = q_pval, egger_intercept_p = egger_int_p,
        steiger_pass_pct = steiger_pass_pct, steiger_max_p = steiger_max_p
      )
    }
  } else {
    if (nrow(dat) == 1) {
      b_raw <- dat$beta.outcome[1] / dat$beta.exposure[1]
      se_v  <- abs(dat$se.outcome[1] / dat$beta.exposure[1])
      pv    <- 2 * pnorm(-abs(b_raw / se_v))
      b_mim <- b_raw * ms
      rows[[1]] <- tibble(
        target = gene, target_class = gene_class, ancestry = ancestry,
        source_mode = source_mode, ld_setting = ld_label,
        exposure = exp_meta$trait, mimic_unit = exp_meta$unit,
        outcome = outcome_name, outcome_label = out_meta$label, outcome_type = out_meta$type,
        method = "Wald ratio", nsnp = 1L,
        mean_F = mean_F, min_F = min_F,
        beta_raw = b_raw, beta_mimic = b_mim, se = se_v, pval = pv,
        effect_mimic = if (out_meta$type == "cc") exp(b_mim) else b_mim,
        ci_lower = if (out_meta$type == "cc") exp(b_mim - 1.96 * se_v) else (b_mim - 1.96 * se_v),
        ci_upper = if (out_meta$type == "cc") exp(b_mim + 1.96 * se_v) else (b_mim + 1.96 * se_v),
        q_pval = NA_real_, egger_intercept_p = NA_real_,
        steiger_pass_pct = steiger_pass_pct, steiger_max_p = steiger_max_p
      )
    } else {
      ld_obj <- signed_ld_matrix(dat, bfile, cached_raw_mat = cached_raw_mat)
      if (!is.null(ld_obj)) {
        d2 <- ld_obj$dat
        mr_inp <- MendelianRandomization::mr_input(
          bx = d2$beta.exposure, bxse = d2$se.exposure,
          by = d2$beta.outcome,  byse = d2$se.outcome,
          corr = ld_obj$ld, snps = d2$SNP
        )
        fit <- tryCatch(MendelianRandomization::mr_ivw(mr_inp, correl = TRUE), error = function(e) NULL)
        if (!is.null(fit)) {
          b_raw <- fit@Estimate
          se_v  <- fit@StdError
          b_mim <- b_raw * ms
          rows[[1]] <- tibble(
            target = gene, target_class = gene_class, ancestry = ancestry,
            source_mode = source_mode, ld_setting = ld_label,
            exposure = exp_meta$trait, mimic_unit = exp_meta$unit,
            outcome = outcome_name, outcome_label = out_meta$label, outcome_type = out_meta$type,
            method = "IVW (LD-adjusted r2<0.10)", nsnp = nrow(d2),
            mean_F = mean(d2$F_stat, na.rm = TRUE), min_F = min(d2$F_stat, na.rm = TRUE),
            beta_raw = b_raw, beta_mimic = b_mim, se = se_v, pval = fit@Pvalue,
            effect_mimic = if (out_meta$type == "cc") exp(b_mim) else b_mim,
            ci_lower = if (out_meta$type == "cc") exp(b_mim - 1.96 * se_v) else (b_mim - 1.96 * se_v),
            ci_upper = if (out_meta$type == "cc") exp(b_mim + 1.96 * se_v) else (b_mim + 1.96 * se_v),
            q_pval = fit@Heter.Stat[2], egger_intercept_p = NA_real_,
            steiger_pass_pct = steiger_pass_pct, steiger_max_p = steiger_max_p
          )
        }
      }
    }
  }
  if (length(rows) == 0) return(NULL)
  list(res = bind_rows(rows), snps = dat)
}

run_coloc_pair <- function(exp_dt, out_dt, exp_meta, out_meta, gene, gene_class, outcome_name, ancestry) {
  if (is.null(exp_dt) || is.null(out_dt) || nrow(exp_dt) < 20 || nrow(out_dt) < 20) return(NULL)
  m <- merge(
    exp_dt[, .(rsid, chr, pos_grch38, ea_e = effect_allele, oa_e = other_allele, eaf_e = eaf, beta_e = beta, se_e = se, pval_e = pval)],
    out_dt[, .(rsid, ea_o = effect_allele, oa_o = other_allele, eaf_o = eaf, beta_o = beta, se_o = se, pval_o = pval)],
    by = "rsid"
  )
  m[, sign_o := fifelse(ea_e == ea_o & oa_e == oa_o, 1,
                fifelse(ea_e == oa_o & oa_e == ea_o, -1, NA_real_))]
  m <- m[!is.na(sign_o)]
  m[, beta_o_aligned := beta_o * sign_o]
  m[, maf_e := pmin(eaf_e, 1 - eaf_e)]
  m[, maf_o := fifelse(!is.na(eaf_o) & eaf_o > 0 & eaf_o < 1, pmin(eaf_o, 1 - eaf_o), maf_e)]
  m <- m[!is.na(maf_e) & maf_e > 1e-4 & !is.na(maf_o) & maf_o > 1e-4 & se_e > 0 & se_o > 0]
  if (nrow(m) < 20) return(NULL)

  d1 <- list(snp = m$rsid, beta = m$beta_e, varbeta = m$se_e^2, MAF = m$maf_e, N = exp_meta$N, type = "quant", sdY = 1)
  if (out_meta$type == "cc") {
    d2 <- list(snp = m$rsid, beta = m$beta_o_aligned, varbeta = m$se_o^2, MAF = m$maf_o,
               N = out_meta$N, s = out_meta$ncase / out_meta$N, type = "cc")
  } else {
    d2 <- list(snp = m$rsid, beta = m$beta_o_aligned, varbeta = m$se_o^2, MAF = m$maf_o,
               N = out_meta$N, type = "quant", sdY = 1)
  }

  fit <- NULL
  capture.output({
    fit <- suppressMessages(suppressWarnings(tryCatch(coloc::coloc.abf(dataset1 = d1, dataset2 = d2), error = function(e) NULL)))
  })
  if (is.null(fit)) return(NULL)

  pp <- fit$summary
  res_tbl <- as_tibble(fit$results) %>% arrange(desc(SNP.PP.H4))
  res_tbl$cum_pp <- cumsum(res_tbl$SNP.PP.H4)
  cs95_idx <- which(res_tbl$cum_pp >= 0.95)[1]
  cs95_n <- if (is.na(cs95_idx)) nrow(res_tbl) else cs95_idx
  lead_snp <- res_tbl$snp[1]
  lead_row <- m[rsid == lead_snp][1]

  verdict <- if (pp["PP.H4.abf"] >= 0.80) "Strong (PP.H4 >= 0.80)"
             else if (pp["PP.H4.abf"] >= 0.50) "Suggestive (0.50 <= PP.H4 < 0.80)"
             else if (pp["PP.H3.abf"] >= 0.50) "Distinct causal signals (PP.H3 >= 0.50)"
             else "Underpowered / Unclear"

  tibble(
    target = gene, target_class = gene_class, ancestry = ancestry,
    exposure = exp_meta$trait, outcome = outcome_name, outcome_label = out_meta$label,
    n_snps = as.integer(pp["nsnps"]),
    PP.H0 = unname(pp["PP.H0.abf"]),
    PP.H1 = unname(pp["PP.H1.abf"]),
    PP.H2 = unname(pp["PP.H2.abf"]),
    PP.H3 = unname(pp["PP.H3.abf"]),
    PP.H4 = unname(pp["PP.H4.abf"]),
    lead_snp = lead_snp,
    lead_pos_grch38 = lead_row$pos_grch38,
    lead_snp_pp_h4 = res_tbl$SNP.PP.H4[1],
    cs95_size = cs95_n,
    coloc_verdict = verdict
  )
}

# --- 4. HbA1c Erythrocytic Confounding Sensitivity Check -----------------------
filter_erythrocytic_hba1c_confounders <- function(exp_snps, mch_dt, mcv_dt, rbc_dt, ery_loci = ERYTHROCYTIC_LOCI,
                                                 p_gw = 5e-8, p_sug = 1e-4) {
  qc <- copy(exp_snps)
  qc[, `:=`(p_MCH = NA_real_, p_MCV = NA_real_, p_RBC = NA_real_, in_ery_locus = FALSE)]

  if (!is.null(mch_dt) && nrow(mch_dt) > 0) {
    idx <- match(qc$rsid, mch_dt$rsid)
    qc[!is.na(idx), p_MCH := mch_dt$pval[idx[!is.na(idx)]]]
  }
  if (!is.null(mcv_dt) && nrow(mcv_dt) > 0) {
    idx <- match(qc$rsid, mcv_dt$rsid)
    qc[!is.na(idx), p_MCV := mcv_dt$pval[idx[!is.na(idx)]]]
  }
  if (!is.null(rbc_dt) && nrow(rbc_dt) > 0) {
    idx <- match(qc$rsid, rbc_dt$rsid)
    qc[!is.na(idx), p_RBC := rbc_dt$pval[idx[!is.na(idx)]]]
  }
  for (el in ery_loci) {
    hit <- qc$chr == el$chr & qc$pos_grch38 >= (el$start - CIS_WINDOW_BP) & qc$pos_grch38 <= (el$end + CIS_WINDOW_BP)
    qc[hit, in_ery_locus := TRUE]
  }
  qc[, min_p_erythrocytic := pmin(p_MCH, p_MCV, p_RBC, na.rm = TRUE)]
  qc[!is.finite(min_p_erythrocytic), min_p_erythrocytic := NA_real_]
  qc[, is_ery_gw_sig := (!is.na(min_p_erythrocytic) & min_p_erythrocytic <= p_gw) | in_ery_locus]
  qc[, is_ery_suggestive := (!is.na(min_p_erythrocytic) & min_p_erythrocytic <= p_sug) | in_ery_locus]

  list(
    all_hba1c       = qc,
    glycemic_pure   = qc[is_ery_gw_sig == FALSE],
    glycemic_strict = qc[is_ery_suggestive == FALSE]
  )
}

run_hba1c_erythrocytic_sensitivity <- function(hba1c_genes = c("GLP1R", "GIPR", "SLC5A2")) {
  cat("\n--- HbA1c Erythrocytic Confounding Sensitivity Check ---\n")
  flush.console()
  sens_rows <- list()
  qc_rows   <- list()

  # A) Partition All-HbA1c vs Glycemic-Pure for metabolic targets (using r2 < 0.10 multi-SNP cis sets & r2 < 0.001)
  for (gene in hba1c_genes) {
    locus    <- GENE_LOCI[[gene]]
    exp_meta <- EXPOSURES$EUR[[gene]]
    exp_dt   <- read_cis_gwas(exp_meta$file, locus)
    clump010 <- safe_ld_clump(exp_dt, R2_CORR, LD_BFILE$EUR, paste0(gene, "_ery_qc_010"))
    if (is.null(clump010) || nrow(clump010) == 0) next
    raw_ld   <- precompute_raw_ld(clump010, LD_BFILE$EUR)

    mch_dt <- read_cis_gwas("EUR_MCH_PanUKBB_GRCh38.tsv.gz", locus)
    mcv_dt <- read_cis_gwas("EUR_MCV_PanUKBB_GRCh38.tsv.gz", locus)
    rbc_dt <- read_cis_gwas("EUR_RBC_PanUKBB_GRCh38.tsv.gz", locus)

    part <- filter_erythrocytic_hba1c_confounders(clump010, mch_dt, mcv_dt, rbc_dt)
    qc_rows[[length(qc_rows) + 1]] <- as_tibble(part$all_hba1c) %>% mutate(target = gene, locus_role = "Drug Target")

    n_all <- nrow(part$all_hba1c)
    n_pure <- nrow(part$glycemic_pure)
    n_strict <- nrow(part$glycemic_strict)
    cat(sprintf("  [%s] (r2<0.10) All-HbA1c=%d | Glycemic-Pure (p_ery>5e-8)=%d | Glycemic-Strict (p_ery>1e-4)=%d\n",
                gene, n_all, n_pure, n_strict))
    flush.console()

    eaf_ref_eur <- read_cis_gwas("EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", locus)
    for (out_name in c("CAD", "T2D", "MASLD", "CKD")) {
      out_meta <- OUTCOMES$EUR[[out_name]]
      out_dt   <- read_cis_gwas(out_meta$file, locus) %>% backfill_eaf(eaf_ref_eur)
      if (is.null(out_dt) || nrow(out_dt) == 0) next

      for (subset_nm in c("All-HbA1c", "Glycemic-Pure", "Glycemic-Strict")) {
        snp_sub <- if (subset_nm == "All-HbA1c") part$all_hba1c else if (subset_nm == "Glycemic-Pure") part$glycemic_pure else part$glycemic_strict
        if (nrow(snp_sub) == 0) next
        mr_fit <- run_mr_suite(snp_sub, out_dt, exp_meta, out_meta, gene, locus$class, out_name, "EUR", subset_nm, LD_BFILE$EUR, "r2_0.10", cached_raw_mat = raw_ld)
        if (!is.null(mr_fit)) {
          sens_rows[[length(sens_rows) + 1]] <- mr_fit$res %>%
            mutate(sensitivity_tier = subset_nm)
        }
      }
    }
  }

  # B) Positive-Control Erythrocytic Loci (TMPRSS6, HFE, G6PD):
  # Quantify how non-glycaemic RBC-turnover loci perturb HbA1c without altering T2D risk
  for (eg in names(ERYTHROCYTIC_LOCI)) {
    el <- ERYTHROCYTIC_LOCI[[eg]]
    exp_dt <- read_cis_gwas("EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", el)
    if (is.null(exp_dt) || nrow(exp_dt) == 0) next
    if (el$chr == "X") {
      # 1000G EUR.bim is autosomal only (1..22); select lead genome-wide significant X-linked cis-SNP
      clumped <- exp_dt[pval <= P_THRESH][order(pval)][1]
      if (nrow(clumped) == 0 || is.na(clumped$rsid[1])) next
    } else {
      clumped <- safe_ld_clump(exp_dt, R2_STRICT, LD_BFILE$EUR, paste0(eg, "_ery_ctrl"))
      if (is.null(clumped) || nrow(clumped) == 0) next
    }

    mch_dt <- read_cis_gwas("EUR_MCH_PanUKBB_GRCh38.tsv.gz", el)
    mcv_dt <- read_cis_gwas("EUR_MCV_PanUKBB_GRCh38.tsv.gz", el)
    rbc_dt <- read_cis_gwas("EUR_RBC_PanUKBB_GRCh38.tsv.gz", el)
    part <- filter_erythrocytic_hba1c_confounders(clumped, mch_dt, mcv_dt, rbc_dt)
    qc_rows[[length(qc_rows) + 1]] <- as_tibble(part$all_hba1c) %>% mutate(target = eg, locus_role = "Erythrocytic Negative Control")

    exp_meta <- list(trait = sprintf("HbA1c (%s erythrocytic control)", eg),
                     file = "EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", N = 400825, type = "quant",
                     mimic_sign = -1, unit = "per 1-SD lower HbA1c (erythrocytic artifact)")
    ctrl_outcomes <- list(
      T2D = OUTCOMES$EUR$T2D,
      CAD = OUTCOMES$EUR$CAD,
      MCH = list(file = "EUR_MCH_PanUKBB_GRCh38.tsv.gz", type = "quant", ncase = NA, nctrl = NA, N = 407992, label = "Mean Corpuscular Haemoglobin (MCH)"),
      MCV = list(file = "EUR_MCV_PanUKBB_GRCh38.tsv.gz", type = "quant", ncase = NA, nctrl = NA, N = 407993, label = "Mean Corpuscular Volume (MCV)"),
      RBC = list(file = "EUR_RBC_PanUKBB_GRCh38.tsv.gz", type = "quant", ncase = NA, nctrl = NA, N = 407995, label = "Red Blood Cell Count")
    )
    for (oname in names(ctrl_outcomes)) {
      om <- ctrl_outcomes[[oname]]
      odt <- read_cis_gwas(om$file, el)
      mr_fit <- run_mr_suite(part$all_hba1c, odt, exp_meta, om, eg, "Erythrocytic Control", oname, "EUR", "Erythrocytic-Control-HbA1c", LD_BFILE$EUR, "r2_0.001")
      if (!is.null(mr_fit)) {
        sens_rows[[length(sens_rows) + 1]] <- mr_fit$res %>%
          filter(method %in% c("Inverse variance weighted", "Wald ratio")) %>%
          mutate(sensitivity_tier = "Erythrocytic-Control")
      }
    }
  }

  sens_df <- bind_rows(sens_rows)
  qc_df   <- bind_rows(qc_rows)
  if (nrow(sens_df) > 0) fwrite(sens_df, file.path(OUT_DIR, "study2_arm1_hba1c_erythrocytic_sensitivity.csv"))
  if (nrow(qc_df) > 0)   fwrite(qc_df,   file.path(OUT_DIR, "study2_arm1_hba1c_instrument_ery_qc.csv"))
  list(sensitivity = sens_df, qc = qc_df)
}

# --- 5. Main execution loop: Arm 1A (EUR) & Arm 1B (SAS) ----------------------
cat("======================================================================\n")
cat(" Study 2 Arm 1: 8-Target Multi-Ancestry Drug-Target MR, MASLD & Coloc\n")
cat("======================================================================\n")

all_mr    <- list()
all_snps  <- list()
all_coloc <- list()

for (gene in names(GENE_LOCI)) {
  locus <- GENE_LOCI[[gene]]
  cat(sprintf("\n[%s] (%s) chr%s:%d-%d (+/-100 kb)\n", gene, locus$class, locus$chr, locus$start, locus$end))
  flush.console()

  exp_meta_eur <- EXPOSURES$EUR[[gene]]
  exp_eur_dt   <- read_cis_gwas(exp_meta_eur$file, locus)
  eaf_ref_eur  <- read_cis_gwas("EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", locus)
  if (is.null(exp_eur_dt) || nrow(exp_eur_dt) == 0) {
    cat(sprintf("  [SKIP] Missing EUR exposure file: %s\n", exp_meta_eur$file))
    next
  }

  clump_eur_001     <- safe_ld_clump(exp_eur_dt, R2_STRICT, LD_BFILE$EUR, paste0(gene, "_EUR_001"))
  clump_eur_010     <- safe_ld_clump(exp_eur_dt, R2_CORR,   LD_BFILE$EUR, paste0(gene, "_EUR_010"))
  clump_eur_sas_001 <- safe_ld_clump(exp_eur_dt, R2_STRICT, LD_BFILE$SAS, paste0(gene, "_EURinSAS_001"))
  clump_eur_sas_010 <- safe_ld_clump(exp_eur_dt, R2_CORR,   LD_BFILE$SAS, paste0(gene, "_EURinSAS_010"))

  raw_ld_eur_010     <- precompute_raw_ld(clump_eur_010, LD_BFILE$EUR)
  raw_ld_eur_sas_010 <- precompute_raw_ld(clump_eur_sas_010, LD_BFILE$SAS)

  cat(sprintf("  EUR instruments: r2<0.001 -> %d SNPs | r2<0.10 -> %d SNPs | EUR-in-SAS r2<0.001 -> %d SNPs\n",
              if (is.null(clump_eur_001)) 0L else nrow(clump_eur_001),
              if (is.null(clump_eur_010)) 0L else nrow(clump_eur_010),
              if (is.null(clump_eur_sas_001)) 0L else nrow(clump_eur_sas_001)))
  flush.console()

  if (!is.null(clump_eur_001)) {
    all_snps[[length(all_snps) + 1]] <- clump_eur_001 %>%
      mutate(target = gene, ancestry = "EUR", ld_setting = "r2_0.001",
             exposure = exp_meta_eur$trait, F_stat = (beta / se)^2)
  }
  if (!is.null(clump_eur_010)) {
    all_snps[[length(all_snps) + 1]] <- clump_eur_010 %>%
      mutate(target = gene, ancestry = "EUR", ld_setting = "r2_0.10",
             exposure = exp_meta_eur$trait, F_stat = (beta / se)^2)
  }

  raw_ld_sas_010 <- NULL
  has_sas_denovo <- gene %in% names(EXPOSURES$SAS_DENOVO)
  if (has_sas_denovo) {
    exp_meta_sas  <- EXPOSURES$SAS_DENOVO[[gene]]
    exp_sas_dt    <- read_cis_gwas(exp_meta_sas$file, locus)
    clump_sas_001 <- safe_ld_clump(exp_sas_dt, R2_STRICT, LD_BFILE$SAS, paste0(gene, "_SAS_001"))
    clump_sas_010 <- safe_ld_clump(exp_sas_dt, R2_CORR,   LD_BFILE$SAS, paste0(gene, "_SAS_010"))
    raw_ld_sas_010 <- precompute_raw_ld(clump_sas_010, LD_BFILE$SAS)
    cat(sprintf("  SAS de novo instruments: r2<0.001 -> %d SNPs | r2<0.10 -> %d SNPs\n",
                if (is.null(clump_sas_001)) 0L else nrow(clump_sas_001),
                if (is.null(clump_sas_010)) 0L else nrow(clump_sas_010)))
    flush.console()
    if (!is.null(clump_sas_001)) {
      all_snps[[length(all_snps) + 1]] <- clump_sas_001 %>%
        mutate(target = gene, ancestry = "SAS_DENOVO", ld_setting = "r2_0.001",
               exposure = exp_meta_sas$trait, F_stat = (beta / se)^2)
    }
  }

  # --- EUR Outcomes ---
  for (out_name in TARGET_OUTCOMES[[gene]]) {
    if (!out_name %in% names(OUTCOMES$EUR)) next
    out_meta <- OUTCOMES$EUR[[out_name]]
    out_dt   <- read_cis_gwas(out_meta$file, locus) %>% backfill_eaf(eaf_ref_eur)
    if (is.null(out_dt) || nrow(out_dt) == 0) next

    r1 <- run_mr_suite(clump_eur_001, out_dt, exp_meta_eur, out_meta, gene, locus$class, out_name, "EUR", "EUR_discovery", LD_BFILE$EUR, "r2_0.001")
    r2 <- run_mr_suite(clump_eur_010, out_dt, exp_meta_eur, out_meta, gene, locus$class, out_name, "EUR", "EUR_discovery", LD_BFILE$EUR, "r2_0.10", raw_ld_eur_010)
    if (!is.null(r1)) all_mr[[length(all_mr) + 1]] <- r1$res
    if (!is.null(r2)) all_mr[[length(all_mr) + 1]] <- r2$res

    if (out_meta$file != exp_meta_eur$file) {
      co <- run_coloc_pair(exp_eur_dt, out_dt, exp_meta_eur, out_meta, gene, locus$class, out_name, "EUR")
      if (!is.null(co)) all_coloc[[length(all_coloc) + 1]] <- co
    }
  }

  # --- SAS Outcomes (De novo SAS where powered + EUR-projected SAS replication) ---
  sas_outcomes_list <- unique(c(TARGET_OUTCOMES[[gene]], "MASLD", "ALT", "HbA1c", "CRP", "WBC", "Platelets"))
  for (out_name in sas_outcomes_list) {
    if (!out_name %in% names(OUTCOMES$SAS)) next
    out_meta <- OUTCOMES$SAS[[out_name]]
    out_dt   <- read_cis_gwas(out_meta$file, locus)
    if (is.null(out_dt) || nrow(out_dt) == 0) next

    rs1 <- run_mr_suite(clump_eur_sas_001, out_dt, exp_meta_eur, out_meta, gene, locus$class, out_name, "SAS", "EUR_projected_in_SAS", LD_BFILE$SAS, "r2_0.001")
    rs2 <- run_mr_suite(clump_eur_sas_010, out_dt, exp_meta_eur, out_meta, gene, locus$class, out_name, "SAS", "EUR_projected_in_SAS", LD_BFILE$SAS, "r2_0.10", raw_ld_eur_sas_010)
    if (!is.null(rs1)) all_mr[[length(all_mr) + 1]] <- rs1$res
    if (!is.null(rs2)) all_mr[[length(all_mr) + 1]] <- rs2$res

    if (has_sas_denovo) {
      rd1 <- run_mr_suite(clump_sas_001, out_dt, exp_meta_sas, out_meta, gene, locus$class, out_name, "SAS", "SAS_denovo", LD_BFILE$SAS, "r2_0.001")
      rd2 <- run_mr_suite(clump_sas_010, out_dt, exp_meta_sas, out_meta, gene, locus$class, out_name, "SAS", "SAS_denovo", LD_BFILE$SAS, "r2_0.10", raw_ld_sas_010)
      if (!is.null(rd1)) all_mr[[length(all_mr) + 1]] <- rd1$res
      if (!is.null(rd2)) all_mr[[length(all_mr) + 1]] <- rd2$res
      co_s <- run_coloc_pair(exp_sas_dt, out_dt, exp_meta_sas, out_meta, gene, locus$class, out_name, "SAS")
      if (!is.null(co_s)) all_coloc[[length(all_coloc) + 1]] <- co_s
    }
  }
}

# Run HbA1c erythrocytic sensitivity analysis
ery_out <- run_hba1c_erythrocytic_sensitivity(c("GLP1R", "GIPR", "SLC5A2"))

mr_df    <- bind_rows(all_mr)
snps_df  <- bind_rows(all_snps) %>% select(target, ancestry, ld_setting, exposure, rsid, chr, pos_grch38, effect_allele, other_allele, eaf, beta, se, pval, F_stat)
coloc_df <- bind_rows(all_coloc)

mr_df <- mr_df %>%
  group_by(ancestry, source_mode, ld_setting, method %in% c("Inverse variance weighted", "Wald ratio", "IVW (LD-adjusted r2<0.10)")) %>%
  mutate(fdr_bh = if (any(method %in% c("Inverse variance weighted", "Wald ratio", "IVW (LD-adjusted r2<0.10)"))) p.adjust(pval, method = "BH") else NA_real_) %>%
  ungroup() %>%
  select(-starts_with("method %in%"))

# --- 6. Cross-Ancestry (EUR vs SAS) Cochran's Q concordance -----------------
prim_methods <- c("Inverse variance weighted", "Wald ratio")
eur_prim <- mr_df %>%
  filter(ancestry == "EUR", ld_setting == "r2_0.001", method %in% prim_methods) %>%
  select(target, target_class, outcome, outcome_label, outcome_type, mimic_unit,
         nsnp_EUR = nsnp, beta_EUR = beta_mimic, se_EUR = se, p_EUR = pval, eff_EUR = effect_mimic)

sas_prim <- mr_df %>%
  filter(ancestry == "SAS", ld_setting == "r2_0.001", method %in% prim_methods) %>%
  arrange(target, outcome, desc(source_mode == "SAS_denovo")) %>%
  distinct(target, outcome, .keep_all = TRUE) %>%
  select(target, outcome, source_SAS = source_mode,
         nsnp_SAS = nsnp, beta_SAS = beta_mimic, se_SAS = se, p_SAS = pval, eff_SAS = effect_mimic)

conc_df <- inner_join(eur_prim, sas_prim, by = c("target", "outcome")) %>%
  mutate(
    w_EUR = 1 / (se_EUR^2),
    w_SAS = 1 / (se_SAS^2),
    beta_pool = (w_EUR * beta_EUR + w_SAS * beta_SAS) / (w_EUR + w_SAS),
    Q_anc = w_EUR * (beta_EUR - beta_pool)^2 + w_SAS * (beta_SAS - beta_pool)^2,
    p_het = pchisq(Q_anc, df = 1, lower.tail = FALSE),
    I2_anc = pmax(0, 100 * (Q_anc - 1) / pmax(Q_anc, 1e-12)),
    same_direction = sign(beta_EUR) == sign(beta_SAS),
    sas_replicated_nominal = same_direction & (p_SAS < 0.05)
  ) %>%
  select(-w_EUR, -w_SAS, -beta_pool)

fwrite(mr_df,    file.path(OUT_DIR, "study2_arm1_mr_results.csv"))
fwrite(snps_df,  file.path(OUT_DIR, "study2_arm1_instruments.csv"))
fwrite(coloc_df, file.path(OUT_DIR, "study2_arm1_coloc_results.csv"))
fwrite(conc_df,  file.path(OUT_DIR, "study2_arm1_eur_vs_sas_concordance.csv"))

# --- 7. Publication Forest Plot (8 Targets EUR vs SAS Clinical Endpoints) -----
plot_df <- mr_df %>%
  filter(ld_setting == "r2_0.001",
         method %in% prim_methods,
         outcome_type == "cc",
         !(ancestry == "SAS" & target == "IL6R" & source_mode == "EUR_projected_in_SAS")) %>%
  left_join(
    coloc_df %>% filter(ancestry == "EUR") %>% select(target, outcome, PP.H4),
    by = c("target", "outcome")
  ) %>%
  mutate(
    ancestry_lbl = ifelse(ancestry == "EUR", "EUR Discovery",
                          ifelse(source_mode == "SAS_denovo", "SAS De Novo pQTL", "SAS (EUR-projected)")),
    target_lbl = factor(target, levels = c("GLP1R", "GIPR", "SLC5A2", "HSD17B13", "PNPLA3", "IL6R", "TYK2", "JAK2")),
    outcome_lbl = factor(outcome_label, levels = rev(c(
      "Coronary Artery Disease", "Heart Failure", "Ischaemic Stroke",
      "Type 2 Diabetes", "Chronic Kidney Disease", "MASLD / Steatotic Liver Disease",
      "Rheumatoid Arthritis", "Pneumonia", "Tuberculosis"
    ))),
    coloc_tag = ifelse(ancestry == "EUR" & !is.na(PP.H4) & PP.H4 >= 0.80,
                       sprintf("H4=%.2f", PP.H4), NA_character_)
  ) %>%
  filter(!is.na(outcome_lbl), is.finite(effect_mimic), ci_lower > 0.001, ci_upper < 100)

if (nrow(plot_df) > 0) {
  p_forest <- ggplot(plot_df, aes(x = effect_mimic, y = outcome_lbl, color = ancestry_lbl, shape = ancestry_lbl)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = pmax(ci_lower, 0.003), xmax = pmin(ci_upper, 25)),
                   position = position_dodge(width = 0.6), height = 0.25, linewidth = 0.6) +
    geom_point(position = position_dodge(width = 0.6), size = 2.3) +
    geom_text(aes(x = pmin(ci_upper, 25) * 1.08, label = coloc_tag),
              position = position_dodge(width = 0.6),
              hjust = 0, size = 2.35, na.rm = TRUE, show.legend = FALSE) +
    facet_wrap(~target_lbl, scales = "free_x", ncol = 4) +
    scale_x_log10(expand = expansion(mult = c(0.06, 0.34))) +
    scale_color_manual(values = c("EUR Discovery" = "#1B4F72", "SAS De Novo pQTL" = "#B03A2E", "SAS (EUR-projected)" = "#D35400")) +
    labs(
      title = "Study 2: Multi-Ancestry Drug-Target Cis-MR Across 8 Metabolic, Hepatic & Inflammatory Targets",
      subtitle = "Odds Ratios (95% CI) oriented to therapeutic target modulation (r2 < 0.001; EUR coloc PP.H4 >= 0.80 labeled)",
      x = "Odds Ratio (95% CI, log scale)",
      y = NULL,
      color = "Cohort / Strategy",
      shape = "Cohort / Strategy"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "#EBF5FB"),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(OUT_DIR, "study2_arm1_forest_plot.pdf"), p_forest, width = 15, height = 9)
  ggsave(file.path(OUT_DIR, "study2_arm1_forest_plot.png"), p_forest, width = 15, height = 9, dpi = 300)
}

cat(sprintf("\n[DONE] Study 2 Arm 1 complete -> %s\n", OUT_DIR))
cat(sprintf("  MR rows: %d | Instruments: %d | Coloc pairs: %d | Concordance pairs: %d | Erythrocytic QC SNPs: %d\n",
            nrow(mr_df), nrow(snps_df), nrow(coloc_df), nrow(conc_df),
            if (!is.null(ery_out$qc)) nrow(ery_out$qc) else 0L))
