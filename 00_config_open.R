## 00_config_open.R - Manuscript B MR configuration (extracted from analysis_open/00_config_open.R, lines 37-50)
## Standalone configuration for 06_mr_two_sample.R; raw GWAS files are not redistributed.

## 文章 B：GWAS 结局表型（以官方 endpoint 版本为准，此处为逻辑标签）
MR_EXPOSURE <- "frailty_index_UKB_TwinGene_2021"   # PMID 34431594
MR_PRIMARY     <- "DPAD_FinnGen_R7"                 # 唯一主结局（官方 R7 manifest: 11,197 例/225,597 对照；预设 OR=1.20 mRnd 功效 21.11%）
MR_SECONDARY   <- "DPN_FinnGen_R9"                  # 次要（1,048 例，低功效，不作无效应结论）
MR_OUTCOMES    <- c(MR_PRIMARY, MR_SECONDARY)
MR_EXPLORATORY <- "DFU_UKB_PAN2020"                 # 仅 130 例，禁止作主结局
MR_MVMR_COVS <- c("BMI", "T2D", "educational_attainment")
MR_MEDIATORS <- c("CRP", "grip_strength", "walking_pace")
MR_P_THRESH  <- 5e-8
MR_R2        <- 0.001
MR_KB        <- 10000
MR_PALINDROMIC_EAF_TOL <- 0.01   # 回文 SNP 剔除阈值 |EAF-0.5| < 0.01，或 EAF 缺失
MR_PRESSO_MIN_SNPS     <- 4      # MR-PRESSO 最少工具变量数；不足时改用 Egger 截距与留一法
MR_F_MIN               <- 10     # 弱工具阈值（预检表 C4）
