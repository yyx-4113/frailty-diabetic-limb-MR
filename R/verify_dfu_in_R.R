## verify_dfu_in_R.R —— R 官方包复核 FI→DFU 探索性 MR
## 运行：cd data_raw/gwas && Rscript.exe verify_dfu_in_R.R
setwd("../../analysis_open")
source("00_config_open.R")
source("06_mr_two_sample.R", chdir = TRUE)
source("../data_raw/gwas/mrnd_functions.R")

RES <- "../data_raw/gwas/results"
OUT <- file.path(RES, "r_dfu_verification.json")
N_FI <- 175226
N_CASE <- 130
N_CTRL <- 420343

d <- read.delim(file.path(RES, "DFU_forward_harmonised.tsv"), check.names = FALSE)
exp_df <- data.frame(
  SNP = d$rsid, beta.exposure = d$beta_exp, se.exposure = d$se_exp,
  effect_allele.exposure = d$ref, other_allele.exposure = d$alt,
  eaf.exposure = d$eaf_exp, pval.exposure = d$pval_exp,
  exposure = "FI", id.exposure = "FI",
  ncase.exposure = 0, ncontrol.exposure = N_FI,
  stringsAsFactors = FALSE
)
out_df <- data.frame(
  SNP = d$rsid, beta.outcome = d$beta_out, se.outcome = d$se_out,
  effect_allele.outcome = d$ref, other_allele.outcome = d$alt,
  eaf.outcome = d$eaf_out, pval.outcome = d$pval_out,
  outcome = "DFU", id.outcome = "DFU",
  ncase.outcome = N_CASE, ncontrol.outcome = N_CTRL,
  stringsAsFactors = FALSE
)
harm <- TwoSampleMR::harmonise_data(exp_df, out_df, action = 1)
stopifnot(nrow(harm) == 14)

res <- TwoSampleMR::mr(harm)
pick <- function(tb, method) tb[tb$method == method, ]
ivw <- pick(res, "Inverse variance weighted")
eg <- pick(res, "MR Egger")
wm <- pick(res, "Weighted median")
wmode <- pick(res, "Weighted mode")
het_df <- TwoSampleMR::mr_heterogeneity(harm)
het <- pick(het_df, "Inverse variance weighted")
pleio <- TwoSampleMR::mr_pleiotropy_test(harm)

# Steiger（与生产脚本一致，显式传 r_exp/r_out）
r_exp <- TwoSampleMR::get_r_from_pn(harm$pval.exposure, N_FI)
r_out <- TwoSampleMR::get_r_from_pn(harm$pval.outcome, N_CASE + N_CTRL)
r_exp_all <- sqrt(sum(r_exp^2))
r_out_all <- sqrt(sum(r_out^2))
st <- TwoSampleMR::mr_steiger(
  p_exp = harm$pval.exposure, p_out = harm$pval.outcome,
  n_exp = N_FI, n_out = N_CASE + N_CTRL,
  r_exp = r_exp_all, r_out = r_out_all)

# mRnd 官方功效（OR=1.20）
pwr <- results_binary(N = N_CASE + N_CTRL, alpha = 0.05, R2xz = r_exp_all^2,
                      K = N_CASE / (N_CASE + N_CTRL), OR = 1.20, epower = NA)$Value[1]

# 留一法与剔除 HLA 位点
ivw_fast <- function(sub) {
  TwoSampleMR::mr(sub, method_list = c("mr_ivw"))[1, ]
}
loo <- lapply(seq_len(nrow(harm)), function(i) {
  iv <- suppressWarnings(ivw_fast(harm[-i, ]))
  data.frame(dropped = harm$SNP[i], b = iv$b, se = iv$se, pval = iv$pval,
             or_ = exp(iv$b), ci_low = exp(iv$b - 1.96 * iv$se),
             ci_high = exp(iv$b + 1.96 * iv$se))
})
loo <- do.call(rbind, loo)
iv_hla <- suppressWarnings(ivw_fast(harm[harm$SNP != "rs9275160", ]))

out <- list(
  n_snps = nrow(harm),
  ivw_b = jsonlite::unbox(ivw$b), ivw_se = jsonlite::unbox(ivw$se),
  ivw_p = jsonlite::unbox(ivw$pval),
  ivw_or = jsonlite::unbox(exp(ivw$b)),
  ivw_lo = jsonlite::unbox(exp(ivw$b - 1.96 * ivw$se)),
  ivw_hi = jsonlite::unbox(exp(ivw$b + 1.96 * ivw$se)),
  Q = jsonlite::unbox(het$Q), Q_p = jsonlite::unbox(het$Q_pval),
  egger_b = jsonlite::unbox(eg$b), egger_p = jsonlite::unbox(eg$pval),
  egger_int = jsonlite::unbox(as.numeric(pleio$egger_intercept)[1]), egger_int_p = jsonlite::unbox(as.numeric(pleio$pval)[1]),
  wm_b = jsonlite::unbox(wm$b), wm_se = jsonlite::unbox(wm$se), wm_p = jsonlite::unbox(wm$pval),
  mode_b = jsonlite::unbox(wmode$b), mode_se = jsonlite::unbox(wmode$se), mode_p = jsonlite::unbox(wmode$pval),
  steiger_r2_exp = jsonlite::unbox(sum(r_exp^2)),
  steiger_r2_out = jsonlite::unbox(sum(r_out^2)),
  steiger_p = jsonlite::unbox(st$steiger_test),
  power_or120 = jsonlite::unbox(pwr),
  drop_hla_b = jsonlite::unbox(iv_hla$b), drop_hla_se = jsonlite::unbox(iv_hla$se),
  drop_hla_p = jsonlite::unbox(iv_hla$pval), drop_hla_or = jsonlite::unbox(exp(iv_hla$b)),
  loo = loo
)
jsonlite::write_json(out, OUT, auto_unbox = TRUE, digits = 12, pretty = TRUE)
cat(sprintf("R DFU IVW b=%.6f se=%.6f p=%.6g OR=%.4f (%.4f-%.4f) Q_p=%.4f Egger_p=%.4f power=%.4f Steiger_p=%.3g dropHLA_p=%.4f\n",
            ivw$b, ivw$se, ivw$pval, exp(ivw$b), exp(ivw$b - 1.96 * ivw$se), exp(ivw$b + 1.96 * ivw$se),
            het$Q_pval, eg$pval, pwr, st$steiger_pval, iv_hla$pval))
