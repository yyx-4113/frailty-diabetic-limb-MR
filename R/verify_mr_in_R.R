## verify_mr_in_R.R —— 用 R (TwoSampleMR / MRPRESSO / MendelianRandomization / mRnd)
## 复核手稿 B 的 Python 等价实现结果，并给出 mRnd 正式功效。
## 运行：Rscript.exe verify_mr_in_R.R
## 所有路径使用相对位置，避免 R 在 Windows 下对中文长绝对路径的编码问题
setwd("../../analysis_open")
source("00_config_open.R")
source("06_mr_two_sample.R", chdir = TRUE)   # 加载生产脚本全部函数
source("../data_raw/gwas/mrnd_functions.R")  # mRnd 官方 results_binary

RES <- "../data_raw/gwas/results"
OUT <- file.path(RES, "r_verification.json")
cat("R version:", R.version.string, "\n")
cat("TwoSampleMR:", as.character(packageVersion("TwoSampleMR")),
    "| MRPRESSO:", as.character(packageVersion("MRPRESSO")),
    "| MendelianRandomization:", as.character(packageVersion("MendelianRandomization")), "\n")

N_FI <- 175226
## 样本量来自 FinnGen 官方 R7/R9 manifest（R7_manifest.tsv / R9_manifest.tsv）
## 注：PMID 37989345 Table 1 将 DPAD 病例数误排为 "111 970"，官方为 11197
N_CASE <- c(DPAD = 11197, DPN = 1048)
N_CTRL <- c(DPAD = 225597, DPN = 374434)

## 从已协调 SNP 表构建 TwoSampleMR 标准输入
make_inputs <- function(file, outcome) {
  d <- read.delim(file.path(RES, file), check.names = FALSE)
  exp_harm <- data.frame(
    SNP = d$rsid, beta.exposure = d$beta_exp, se.exposure = d$se_exp,
    effect_allele.exposure = d$ea, other_allele.exposure = d$oa,
    eaf.exposure = d$eaf_exp, pval.exposure = d$pval_exp,
    exposure = "FI", id.exposure = "FI",
    ncase.exposure = 0, ncontrol.exposure = N_FI,
    stringsAsFactors = FALSE
  )
  out_df <- data.frame(
    SNP = d$rsid, beta = d$beta_out, se = d$se_out,
    effect_allele = d$ea, other_allele = d$oa,
    eaf = d$eaf_out, pval = d$pval_out,
    ncase = if (outcome == "DPAD") N_CASE["DPAD"] else N_CASE["DPN"],
    ncontrol = if (outcome == "DPAD") N_CTRL["DPAD"] else N_CTRL["DPN"],
    stringsAsFactors = FALSE
  )
  list(exp_harm = exp_harm, out_df = out_df)
}

make_rev_inputs <- function(file, exposure) {
  d <- read.delim(file.path(RES, file), check.names = FALSE)
  exp_harm <- data.frame(
    SNP = d$rsid, beta.exposure = d$beta_exp, se.exposure = d$se_exp,
    effect_allele.exposure = d$ea, other_allele.exposure = d$oa,
    eaf.exposure = d$eaf_exp, pval.exposure = d$pval_exp,
    exposure = exposure, id.exposure = exposure,
    ncase.exposure = N_CASE[exposure], ncontrol.exposure = N_CTRL[exposure],
    stringsAsFactors = FALSE
  )
  out_df <- data.frame(
    SNP = d$rsid, beta = d$beta_out, se = d$se_out,
    effect_allele = d$ea, other_allele = d$oa,
    eaf = d$eaf_out, pval = d$pval_out,
    ncase = 0, ncontrol = N_FI,
    stringsAsFactors = FALSE
  )
  list(exp_harm = exp_harm, out_df = out_df)
}

summary_one <- function(label, res) {
  ivw <- res$ivw[res$ivw$method == "Inverse variance weighted", ]
  eg <- res$sensitivity[res$sensitivity$method == "MR Egger", ]
  wm <- res$sensitivity[res$sensitivity$method == "Weighted median", ]
  wmode <- res$sensitivity[res$sensitivity$method == "Weighted mode", ]
  het <- res$heterogeneity[res$heterogeneity$method == "Inverse variance weighted", ]
  list(
    label = label, n_snps = res$n_snps,
    ivw_b = ivw$b, ivw_se = ivw$se, ivw_p = ivw$pval,
    ivw_lo = ivw$b - 1.96 * ivw$se, ivw_hi = ivw$b + 1.96 * ivw$se,
    egger_b = if (nrow(eg)) eg$b else NA_real_, egger_p = if (nrow(eg)) eg$pval else NA_real_,
    wm_b = if (nrow(wm)) wm$b else NA_real_, wm_se = if (nrow(wm)) wm$se else NA_real_,
    wm_p = if (nrow(wm)) wm$pval else NA_real_,
    mode_b = if (nrow(wmode)) wmode$b else NA_real_, mode_se = if (nrow(wmode)) wmode$se else NA_real_,
    mode_p = if (nrow(wmode)) wmode$pval else NA_real_,
    Q = if (nrow(het)) het$Q else NA_real_, Q_p = if (nrow(het)) het$Q_pval else NA_real_,
    egger_intercept_p = if (!is.null(res$pleiotropy)) res$pleiotropy$pval else NA_real_,
    steiger_p = if (!is.null(res$steiger)) res$steiger$steiger_test else NA_real_,
    steiger_r2_exp = if (!is.null(res$steiger)) res$steiger$r2_exp else NA_real_,
    steiger_r2_out = if (!is.null(res$steiger)) res$steiger$r2_out else NA_real_,
    steiger_dir = if (!is.null(res$steiger)) as.character(res$steiger$correct_causal_direction) else NA_character_,
    presso = if (!is.null(res$mr_presso) && !is.null(res$mr_presso[["Main MR results"]])) {
      mm <- res$mr_presso[["Main MR results"]]
      gt <- res$mr_presso[["MR-PRESSO results"]][["Global Test"]]
      list(global_p = gt$Pvalue, rss_obs = gt$RSSobs,
           raw_b = mm[["Causal Estimate"]][1],
           corrected_b = mm[["Causal Estimate"]][2])
    } else if (!is.null(res$mr_presso$reason)) {
      list(reason = res$mr_presso$reason)
    } else NULL,
    loo_min_b = if (!is.null(res$leave_one_out)) {
      vals <- vapply(Filter(Negate(is.null), res$leave_one_out), function(x) as.numeric(x$b[1]), numeric(1))
      if (length(vals)) min(vals) else NA_real_
    } else NA_real_,
    loo_max_b = if (!is.null(res$leave_one_out)) {
      vals <- vapply(Filter(Negate(is.null), res$leave_one_out), function(x) as.numeric(x$b[1]), numeric(1))
      if (length(vals)) max(vals) else NA_real_
    } else NA_real_,
    weak_instrument = res$weak_instrument
  )
}

tasks <- list(
  list("FI->DPAD", "DPAD_forward_harmonised.tsv", "forward", "DPAD_forward", "DPAD"),
  list("DPAD->FI", "DPAD_reverse_harmonised.tsv", "reverse", "DPAD_reverse", "DPAD"),
  list("FI->DPN", "DPN_forward_harmonised.tsv", "forward", "DPN_forward", "DPN"),
  list("DPN->FI", "DPN_reverse_harmonised.tsv", "reverse", "DPN_reverse", "DPN")
)

results <- list()
for (t in tasks) {
  inp <- if (t[[3]] == "forward") make_inputs(t[[2]], t[[5]]) else make_rev_inputs(t[[2]], t[[5]])
  res <- tryCatch(run_two_sample_mr(inp$exp_harm, inp$out_df, t[[4]], t[[3]]),
                  error = function(e) { cat("ERROR", t[[1]], conditionMessage(e), "\n"); NULL })
  if (!is.null(res)) {
    results[[t[[1]]]] <- summary_one(t[[1]], res)
    cat(sprintf("[%s] IVW b=%.6f se=%.6f p=%.5g | Q_p=%.4g | Egger_p=%.4g | Steiger_p=%.3g\n",
                t[[1]], results[[t[[1]]]]$ivw_b, results[[t[[1]]]]$ivw_se,
                results[[t[[1]]]]$ivw_p, results[[t[[1]]]]$Q_p,
                results[[t[[1]]]]$egger_intercept_p, results[[t[[1]]]]$steiger_p))
  }
}

## 留一法：剔除 rs9275160 后的 FI->DPAD（TwoSampleMR）
inp <- make_inputs("DPAD_forward_harmonised.tsv", "DPAD")
sub <- inp$exp_harm[inp$exp_harm$SNP != "rs9275160", ]
sub_out <- inp$out_df[inp$out_df$SNP != "rs9275160", ]
res_drop <- run_two_sample_mr(sub, sub_out, "DPAD_forward_drop_HLA", "forward")
loo_hla <- res_drop$ivw[res_drop$ivw$method == "Inverse variance weighted", ]
cat(sprintf("[FI->DPAD drop rs9275160] b=%.6f se=%.6f p=%.5g\n", loo_hla$b, loo_hla$se, loo_hla$pval))

## mRnd 官方功效（results_binary，Brion et al. 2013）
d_fwd <- read.delim(file.path(RES, "DPAD_forward_harmonised.tsv"), check.names = FALSE)
r2_fi <- sum(TwoSampleMR::get_r_from_pn(d_fwd$pval_exp, N_FI)^2, na.rm = TRUE)
cat(sprintf("[FI] R2 from 14 instruments (N=%d) = %.6f\n", N_FI, r2_fi))
p_dpad <- results_binary(N = N_CASE["DPAD"] + N_CTRL["DPAD"], alpha = 0.05,
                         R2xz = r2_fi, K = N_CASE["DPAD"] / (N_CASE["DPAD"] + N_CTRL["DPAD"]),
                         OR = 1.20, epower = NA)
p_dpn <- results_binary(N = N_CASE["DPN"] + N_CTRL["DPN"], alpha = 0.05,
                        R2xz = r2_fi, K = N_CASE["DPN"] / (N_CASE["DPN"] + N_CTRL["DPN"]),
                        OR = 1.20, epower = NA)
cat(sprintf("[mRnd] DPAD OR=1.20 power=%.6f (NCP=%.4f, F=%.2f)\n", p_dpad$Value[1], p_dpad$Value[2], p_dpad$Value[3]))
cat(sprintf("[mRnd] DPN  OR=1.20 power=%.6f (NCP=%.4f, F=%.2f)\n", p_dpn$Value[1], p_dpn$Value[2], p_dpn$Value[3]))

## MVMR 复核（MendelianRandomization::mr_mvinput，对角协方差）
mv <- read.delim(file.path(RES, "mvmr_dataset.tsv"), check.names = FALSE)
bx <- as.matrix(mv[, c("b_FI", "b_BMI", "b_T2D", "b_EDU")])
sebx <- as.matrix(mv[, c("se_FI", "se_BMI", "se_T2D", "se_EDU")])
fit_mv <- MendelianRandomization::mr_mvivw(
  MendelianRandomization::mr_mvinput(bx = bx, bxse = sebx,
                                     by = mv$beta_out, byse = mv$se_out,
                                     correlation = diag(nrow(bx))))
cf <- compute_conditional_f(bx, sebx)
eg_mv <- MendelianRandomization::mr_mvegger(
  MendelianRandomization::mr_mvinput(bx = bx, bxse = sebx,
                                     by = mv$beta_out, byse = mv$se_out,
                                     correlation = diag(nrow(bx))))
cat("[MVMR] betas:", paste(round(fit_mv@Estimate, 6), collapse = ", "), "\n")
cat("[MVMR] Sanderson cond F:", paste(round(cf, 3), collapse = ", "), "\n")
cat("[MVMR] Q:", round(fit_mv@Heter.Stat[1], 3), "p:", signif(fit_mv@Heter.Stat[2], 4),
    "| Egger int:", round(eg_mv@Intercept, 5), "p:", signif(eg_mv@Pvalue.Int, 4), "\n")

out <- list(
  r_version = R.version.string,
  package_versions = list(
    TwoSampleMR = as.character(packageVersion("TwoSampleMR")),
    MRPRESSO = as.character(packageVersion("MRPRESSO")),
    MendelianRandomization = as.character(packageVersion("MendelianRandomization"))
  ),
  mr = results,
  drop_hla = list(b = loo_hla$b, se = loo_hla$se, pval = loo_hla$pval),
  mRnd_power = list(
    DPAD = list(power = p_dpad$Value[1], NCP = p_dpad$Value[2], F = p_dpad$Value[3]),
    DPN = list(power = p_dpn$Value[1], NCP = p_dpn$Value[2], F = p_dpn$Value[3])
  ),
  mvmr = list(beta = as.numeric(fit_mv@Estimate), se = as.numeric(fit_mv@StdError),
              pval = as.numeric(fit_mv@Pvalue), conditional_f_sanderson = as.numeric(cf),
              heter_Q = as.numeric(fit_mv@Heter.Stat[1]),
              heter_p = as.numeric(fit_mv@Heter.Stat[2]),
              egger_oriented_intercept = as.numeric(eg_mv@Intercept),
              egger_oriented_intercept_p = as.numeric(eg_mv@Pvalue.Int))
)
jsonlite::write_json(out, OUT, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("WROTE:", OUT, "\n")
