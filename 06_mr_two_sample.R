## 06_mr_two_sample.R —— 文章 B：FI GWAS → DPAD/DPN 的双向 MR、MVMR 与两步中介 MR
## 输入契约：exp_dat / out_df 为 TwoSampleMR 格式 data.frame
##           (SNP, beta, se, effect_allele, other_allele, eaf, pval, ncase, ncontrol)
##           ncase/ncontrol 为 Steiger 方向检验与 mRnd 功效估计所必需；
##           若汇总统计无该列，须在读取时按各 GWAS 官方样本量补齐。
## 仅使用公开汇总统计；DFU（130 例）仅作探索，不得作为主结局。
## v2.2（R11）：空集保护、单工具 Wald ratio 分支、MR-PRESSO（>=4 SNP）、留一法、
##              条件 F（WLS 第一阶段偏 F 近似）、回文 SNP 阈值 MR_PALINDROMIC_EAF_TOL。
source("00_config_open.R")

## 不可估计 / 空工具集的标准返回对象
## 设计原则：工具不足时显式标注不可估计，严禁静默报错或误读为「无因果效应」
empty_mr_result <- function(reason, direction = NA_character_, outcome_label = NA_character_) {
  res <- list(
    feasible = FALSE, reason = reason, direction = direction,
    n_snps = 0L, ivw = NULL, sensitivity = NULL, heterogeneity = NULL,
    pleiotropy = NULL, mr_presso = NULL, leave_one_out = NULL,
    steiger = NULL, power = NULL,
    f_stats = NULL, weak_instrument = NA
  )
  attr(res, "outcome") <- outcome_label
  res
}

## 从指定 GWAS 中提取独立显著位点作为工具变量
## 关键：正向 MR 的工具变量来自 FI GWAS，反向 MR 的工具变量必须来自结局 GWAS，
##       严禁复用正向的 14 个 FI 位点充当反向工具变量。
## 无显著位点时返回 NULL，由上层函数转为 empty_mr_result。
harmonize_and_clump <- function(gwas_df, LD_bfile = NULL, p_thresh = MR_P_THRESH) {
  stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))
  if (is.null(LD_bfile) || !file.exists(paste0(LD_bfile, ".bed"))) {
    stop("请提供 1000G EUR LD 参考面板的 plink bfile 前缀（LD_bfile）后运行 clump_data")
  }
  exp <- TwoSampleMR::format_data(gwas_df, type = "exposure",
                                  snp_col = "SNP", beta_col = "beta",
                                  se_col = "se", effect_allele_col = "effect_allele",
                                  other_allele_col = "other_allele",
                                  eaf_col = "eaf", pval_col = "pval",
                                  ncase_col = "ncase", ncontrol_col = "ncontrol")
  exp <- exp[exp$pval.exposure < p_thresh, ]
  if (nrow(exp) == 0L) return(NULL)
  TwoSampleMR::clump_data(exp, clump_kb = MR_KB, clump_r2 = MR_R2,
                          clump_p1 = 1, clump_p2 = 1,
                          pop = "EUR", bfile = LD_bfile)
}

run_two_sample_mr <- function(exp_harm, out_df, outcome_label,
                              direction = c("forward", "reverse"),
                              palindromic_eaf_tol = MR_PALINDROMIC_EAF_TOL) {
  stopifnot(requireNamespace("TwoSampleMR", quietly = TRUE))
  direction <- match.arg(direction)
  if (is.null(exp_harm) || nrow(exp_harm) == 0L) {
    return(empty_mr_result("工具变量为空，MR 不可估计（非无因果效应）", direction, outcome_label))
  }
  for (col in c("ncase", "ncontrol")) {
    if (!col %in% names(out_df)) stop(paste("out_df 缺少必需列:", col))
  }
  out <- TwoSampleMR::format_data(out_df, type = "outcome",
                                  snp_col = "SNP", beta_col = "beta",
                                  se_col = "se", effect_allele_col = "effect_allele",
                                  other_allele_col = "other_allele",
                                  eaf_col = "eaf", pval_col = "pval",
                                  ncase_col = "ncase", ncontrol_col = "ncontrol")
  ## action=1：不在 harmonise_data 内部按硬编码 0.08 剔除回文位点，
  ##          交由下方 MR_PALINDROMIC_EAF_TOL 统一控制，与 Python 实现口径一致。
  dat <- TwoSampleMR::harmonise_data(exp_harm, out, action = 1)
  ## 回文 SNP 在 EAF 缺失或接近 0.5 时剔除（SAP B2；阈值见 MR_PALINDROMIC_EAF_TOL）
  is_palindromic_local <- function(a1, a2) {
    a <- toupper(as.character(a1)); b <- toupper(as.character(a2))
    (a == "A" & b == "T") | (a == "T" & b == "A") |
      (a == "C" & b == "G") | (a == "G" & b == "C")
  }
  if ("eaf.exposure" %in% names(dat) && "eaf.outcome" %in% names(dat)) {
    pal <- is_palindromic_local(dat$effect_allele.exposure, dat$other_allele.exposure) &
      (is.na(dat$eaf.exposure) | is.na(dat$eaf.outcome) |
         abs(dat$eaf.exposure - 0.5) < palindromic_eaf_tol)
    dat <- dat[!pal, ]
  }
  dat <- dat[!is.na(dat$beta.outcome), ]
  if (nrow(dat) == 0L) {
    return(empty_mr_result("harmonisation / 回文剔除后无可用 SNP，MR 不可估计", direction, outcome_label))
  }
  n_exp <- as.integer(median(dat$ncase.exposure + dat$ncontrol.exposure, na.rm = TRUE))
  n_out <- as.integer(median(dat$ncase.outcome + dat$ncontrol.outcome, na.rm = TRUE))
  ## 逐个 SNP F 统计量（连续暴露 F = beta^2 / se^2；反向二分类暴露须按有效样本量另行换算）
  f_stats <- (dat$beta.exposure / dat$se.exposure)^2
  weak_instrument <- any(f_stats < MR_F_MIN, na.rm = TRUE)
  ## Steiger：TwoSampleMR >=0.7.10 的 mr_steiger 需显式传入 r_exp / r_out
  r_exp <- sqrt(sum(TwoSampleMR::get_r_from_pn(dat$pval.exposure, n_exp)^2, na.rm = TRUE))
  r_out <- sqrt(sum(TwoSampleMR::get_r_from_pn(dat$pval.outcome, n_out)^2, na.rm = TRUE))
  steiger <- TwoSampleMR::mr_steiger(
    p_exp = dat$pval.exposure, p_out = dat$pval.outcome,
    n_exp = n_exp, n_out = n_out, r_exp = r_exp, r_out = r_out)
  ## 功效：TwoSampleMR >=0.7.10 已移除 power.estimate，改用 mRnd 官方 results_binary
  ##       （须先 source("mRnd/functions.R")；二分类结局适用，连续结局返回不可估计）
  n_case_out <- as.numeric(median(dat$ncase.outcome, na.rm = TRUE))
  power <- if (exists("results_binary", mode = "function") && is.finite(n_case_out) && n_case_out > 0) {
    results_binary(N = n_out, alpha = 0.05, R2xz = r_exp^2,
                   K = n_case_out / n_out, OR = 1.20, epower = NA)
  } else {
    list(feasible = FALSE,
         reason = "未加载 mRnd results_binary 或结局为连续变量，二分类 mRnd 功效不可估计")
  }

  ## 单工具变量：仅 Wald ratio，不做 Q / Egger / MR-PRESSO / 留一法
  if (nrow(dat) < 2L) {
    res <- list(
      feasible = TRUE, direction = direction, n_snps = nrow(dat),
      ivw = TwoSampleMR::mr(dat, method_list = c("mr_wald_ratio")),
      sensitivity = NULL, heterogeneity = NULL, pleiotropy = NULL,
      mr_presso = list(feasible = FALSE,
                       reason = "仅 1 个工具变量，MR-PRESSO/Egger/Q 不可运行"),
      leave_one_out = NULL, steiger = steiger, power = power,
      f_stats = f_stats, weak_instrument = weak_instrument)
    attr(res, "outcome") <- outcome_label
    if (outcome_label == MR_EXPLORATORY) {
      attr(res, "warning") <-
        "DFU 公开 GWAS 仅 130 例且与 FI GWAS 共享 UKB 样本，仅探索性、须评估单样本重叠偏倚，不得作主结论"
    }
    return(res)
  }

  ## MR-PRESSO：工具变量数 >= MR_PRESSO_MIN_SNPS 时运行；异常捕获避免整条管线中断
  if (nrow(dat) >= MR_PRESSO_MIN_SNPS && requireNamespace("MRPRESSO", quietly = TRUE)) {
    presso_df <- data.frame(
      BetaOutcome = as.numeric(dat$beta.outcome),
      BetaExposure = as.numeric(dat$beta.exposure),
      SdOutcome = as.numeric(dat$se.outcome),
      SdExposure = as.numeric(dat$se.exposure))
    mr_presso <- tryCatch(
      MRPRESSO::mr_presso(
        BetaOutcome = "BetaOutcome", BetaExposure = "BetaExposure",
        SdOutcome = "SdOutcome", SdExposure = "SdExposure",
        data = presso_df, OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
        NbDistribution = 1000, SignifThreshold = 0.05, seed = 12345),
      error = function(e) list(
        feasible = FALSE,
        reason = paste("MR-PRESSO 运行失败:", conditionMessage(e))))
  } else {
    mr_presso <- list(
      feasible = FALSE,
      reason = if (nrow(dat) < MR_PRESSO_MIN_SNPS) {
        paste("Instrument count <", MR_PRESSO_MIN_SNPS,
              "; MR-PRESSO skipped per protocol, use Egger intercept and leave-one-out")
      } else "MRPRESSO package not available")
  }

  ## 留一法：逐一剔除工具变量后的 IVW 估计
  leave_one_out <- lapply(seq_len(nrow(dat)), function(i) {
    sub <- dat[-i, ]
    if (nrow(sub) < 2L) return(NULL)
    TwoSampleMR::mr(sub, method_list = c("mr_ivw"))
  })
  if ("SNP" %in% names(dat)) {
    names(leave_one_out) <- dat$SNP
  } else {
    names(leave_one_out) <- paste0("drop_", seq_len(nrow(dat)))
  }

  res <- list(
    feasible = TRUE, direction = direction,
    ivw = TwoSampleMR::mr(dat, method_list = c("mr_ivw")),
    sensitivity = TwoSampleMR::mr(dat, method_list = c(
      "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")),
    heterogeneity = TwoSampleMR::mr_heterogeneity(dat),
    pleiotropy = TwoSampleMR::mr_pleiotropy_test(dat),
    mr_presso = mr_presso,
    leave_one_out = leave_one_out,
    steiger = steiger, power = power, n_snps = nrow(dat),
    f_stats = f_stats, weak_instrument = weak_instrument)
  attr(res, "outcome") <- outcome_label
  if (outcome_label == MR_EXPLORATORY) {
    attr(res, "warning") <-
      "DFU 公开 GWAS 仅 130 例且与 FI GWAS 共享 UKB 样本，仅探索性、须评估单样本重叠偏倚，不得作主结论"
  }
  res
}

## 双向 MR：正向以 FI 位点为 IV；反向以结局位点为 IV
## 任一方向无合格工具时返回该方向 feasible=FALSE，另一方向照常输出
run_bidirectional_mr <- function(fi_gwas, outcome_gwas, LD_bfile, outcome_label) {
  iv_forward <- harmonize_and_clump(fi_gwas, LD_bfile)
  iv_reverse <- harmonize_and_clump(outcome_gwas, LD_bfile)
  forward <- if (is.null(iv_forward)) {
    empty_mr_result("正向暴露 GWAS 无 P<5e-8 独立位点，MR 不可估计", "forward", outcome_label)
  } else {
    run_two_sample_mr(iv_forward, outcome_gwas, outcome_label, "forward")
  }
  reverse <- if (is.null(iv_reverse)) {
    empty_mr_result("反向结局 GWAS 无 P<5e-8 独立位点，按预设规则报告不可估计而非无关联",
                    "reverse", outcome_label)
  } else {
    run_two_sample_mr(iv_reverse, fi_gwas, outcome_label, "reverse")
  }
  list(forward = forward, reverse = reverse)
}

## 条件 F（Sanderson 与 Windmeijer 2016，PMID 29129953；Sanderson 等 2019，PMID 30535378）：
##   F_{k|-k} = min_delta Q(delta)/(J-K+1)
## 独立工具与独立暴露 GWAS 下 Sigma_gamma 为对角，迭代 WLS 求 delta，
## 权重 w_j = 1/(se_{j,k}^2 + sum_m delta_m^2 se_{j,m}^2)，与 Python mvmr_core.conditional_f 一致。
## 说明：这是汇总统计层面对角协方差近似，非需要各暴露样本量与工具相关矩阵的精确
##       Sanderson–Windmeijer GLS 版本；阈值参照 MR_F_MIN（C4）。
compute_conditional_f <- function(bx, sebx) {
  J <- nrow(bx); K <- ncol(bx)
  if (J <= K) return(rep(NA_real_, K))
  vapply(seq_len(K), function(k) {
    cols <- setdiff(seq_len(K), k)
    Z <- bx[, cols, drop = FALSE]
    sz <- sebx[, cols, drop = FALSE]
    x <- bx[, k]
    sx <- sebx[, k]
    delta <- rep(0, K - 1L)
    for (it in seq_len(20L)) {
      v <- sx^2 + rowSums((sz * rep(delta, each = J))^2)
      w <- 1 / v
      ZwZ <- crossprod(Z, w * Z)
      if (!is.finite(det(ZwZ)) || det(ZwZ) <= 0) break
      nd <- as.numeric(solve(ZwZ, crossprod(Z, w * x)))
      if (max(abs(nd - delta)) < 1e-9) { delta <- nd; break }
      delta <- nd
    }
    v <- sx^2 + rowSums((sz * rep(delta, each = J))^2)
    r <- x - as.numeric(Z %*% delta)
    Q <- sum(r^2 / v)
    as.numeric(Q / (J - K + 1L))
  }, numeric(1))
}

## 多变量 MR（FI 直接效应，调整 BMI / T2D / 教育）
## mvmr_dat 须由 TwoSampleMR::mv_extract_exposures 生成（含 bx/bxy/sebx/sey/cov）；
## 第一列须为目标暴露 FI。
run_mvmr <- function(mvmr_dat) {
  stopifnot(requireNamespace("MendelianRandomization", quietly = TRUE))
  ## MendelianRandomization >=0.9 使用 bxse/by/byse；工具独立时 correlation 取单位阵
  obj <- MendelianRandomization::mr_mvinput(
    bx = mvmr_dat$bx, bxse = mvmr_dat$sebx,
    by = mvmr_dat$bxy, byse = mvmr_dat$sey,
    correlation = diag(nrow(mvmr_dat$bx)))
  fit <- MendelianRandomization::mr_mvivw(obj)
  cond_f <- compute_conditional_f(mvmr_dat$bx, mvmr_dat$sebx)
  proxy_f <- (mvmr_dat$bx[, 1] / mvmr_dat$sebx[, 1])^2 / ncol(mvmr_dat$bx)
  list(fit = fit,
       beta = as.numeric(fit@Estimate),
       se = as.numeric(fit@StdError),
       pval = as.numeric(fit@Pvalue),
       conditional_f = cond_f,
       conditional_f_median = stats::median(cond_f, na.rm = TRUE),
       conditional_f_min = min(cond_f, na.rm = TRUE),
       conditional_f_proxy = stats::median(proxy_f, na.rm = TRUE),
       weak_instrument = any(cond_f < MR_F_MIN, na.rm = TRUE),
       conditional_f_method = "Sanderson two-sample conditional F with diagonal Sigma_gamma (independent instruments; not exact SW GLS)")
}

## 两步 MR 中介（FI → 中介 → 结局）：a 路径 + b 路径 + 间接效应与中介比例
## 仅在正向主效应显著且 Steiger 方向成立时作中介解释；条件 F 与多效性须同时报告。
run_two_step_mediation <- function(fi_gwas, med_gwas, out_gwas, LD_bfile, label = "mediator") {
  a_iv <- harmonize_and_clump(fi_gwas, LD_bfile)
  b_iv <- harmonize_and_clump(med_gwas, LD_bfile)
  total_iv <- harmonize_and_clump(fi_gwas, LD_bfile)
  if (is.null(a_iv) || is.null(b_iv) || is.null(total_iv)) {
    return(empty_mr_result("两步中介的某条路径无合格工具变量，中介 MR 不可估计",
                           "forward", label))
  }
  a <- run_two_sample_mr(a_iv, med_gwas, label, "forward")
  b <- run_two_sample_mr(b_iv, out_gwas, label, "forward")
  total <- run_two_sample_mr(total_iv, out_gwas, label, "forward")
  if (!isTRUE(a$feasible) || !isTRUE(b$feasible) || !isTRUE(total$feasible)) {
    return(empty_mr_result("两步中介的某条路径 harmonisation 后无可用 SNP，中介 MR 不可估计",
                           "forward", label))
  }
  a_beta <- unname(as.numeric(a$ivw$b)[1])
  b_beta <- unname(as.numeric(b$ivw$b)[1])
  c_beta <- unname(as.numeric(total$ivw$b)[1])
  indirect <- a_beta * b_beta
  list(feasible = TRUE, a = a$ivw, b = b$ivw, total = total$ivw,
       indirect_beta = indirect,
       proportion_mediated = ifelse(is.finite(c_beta) && abs(c_beta) > 1e-6,
                                    indirect / c_beta, NA_real_),
       caveat = paste("简化两步 MR；若中介与 FI 存在水平多效性，须以 MVMR 调整 FI 后重估 b 路径；",
                      "仅当总效应显著、a/b/总效应同向、Steiger 方向成立且条件 F 达标时解释中介比例"))
}
