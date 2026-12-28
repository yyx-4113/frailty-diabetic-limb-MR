setwd("../../analysis_open")
source("00_config_open.R")
source("06_mr_two_sample.R", chdir = TRUE)
d <- read.delim("../data_raw/gwas/results/DPAD_forward_harmonised.tsv")
ex <- data.frame(SNP = d$rsid, beta.exposure = d$beta_exp, se.exposure = d$se_exp,
                 effect_allele.exposure = d$ea, other_allele.exposure = d$oa,
                 eaf.exposure = d$eaf_exp, pval.exposure = d$pval_exp,
                 exposure = "FI", id.exposure = "FI", ncase.exposure = 0, ncontrol.exposure = 175226)
ou <- data.frame(SNP = d$rsid, beta = d$beta_out, se = d$se_out,
                 effect_allele = d$ea, other_allele = d$oa, eaf = d$eaf_out,
                 pval = d$pval_out, ncase = 0, ncontrol = 175226)
r <- run_two_sample_mr(ex, ou, "DPAD_forward", "forward")
cat("names:", paste(names(r$mr_presso), collapse = "|"), "\n")
str(r$mr_presso, max.level = 2)
