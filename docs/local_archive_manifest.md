# 手稿 B 版本化归档清单：GWAS 表型 ID / endpoint 版本 / 分析代码

**归档日期**：2026-12-26｜**对应手稿**：`论文手稿B_衰弱指数与糖尿病下肢并发症_MR.md` v3.7｜**归档范围**：手稿 B 全部实际使用的公开汇总统计、表型标识、endpoint 版本、主分析与复核代码、结果与图形。路径均相对于 `D:/2026.12/衰弱的转变与糖尿病足/`。

## 1 GWAS 表型 ID 与 endpoint 版本对照

| 角色 | 表型 / endpoint | 数据源与版本 | 表型 ID / 文件名 | 样本量（核验来源） | 基因组构建 / 定义 | 本地文件（SHA-256 前 16 位） |
|---|---|---|---|---|---|---|
| 暴露 | Frailty index（FI） | GWAS Catalog，Atkins 等 2021 [PMID 34431594] | `GCST90020053`（harmonised） | n=175,226（UKB 164,610＋Swedish TwinGene 10,616；14 位点） | GRCh38；49/44 项自报缺陷 | `data_raw/gwas/FI_GCST90020053.h.tsv.gz` `75dda4d3f0cd10b6` |
| 唯一主结局 | DPAD（Peripheral atherosclerosis，Comorbidities of Diabetes） | FinnGen **R7**，官方 `summary_stats/` | `DM_PERIPHATHERO` → `finngen_R7_DM_PERIPHATHERO.gz` | **11,197 例 / 225,597 对照**（`R7_manifest.tsv`） | GRCh38；芬兰生物样本库＋国家健康登记 EHR/ICD | `data_raw/gwas/FINNGEN_R7_DM_PERIPHATHERO.gz` `d0583cea944f0ea9`；`data_raw/gwas/R7_manifest.tsv` `4fe55139f5b501dd` |
| 次要结局 | DPN（Diabetic polyneuropathy，Diabetes endpoints） | FinnGen **R9**，官方 `summary_stats/` | `DM_POLYNEURO` → `finngen_R9_DM_POLYNEURO.gz` | **1,048 例 / 374,434 对照**（`R9_manifest.tsv`） | GRCh38；同上 | `data_raw/gwas/FINNGEN_R9_DM_POLYNEURO.gz` `bb5a80428595ca08`；`data_raw/gwas/R9_manifest.tsv` `13f3866a224e3547` |
| 探索结局 | DFU 相关自报「diabetic neuropathy/ulcers」 | Pan-UKBB EUR 分层，GRCh37 | `categorical-20002-both_sexes-1468.tsv.bgz`（UKB field 20002 code 1468） | **130 例 / 420,343 对照**（`phenotype_manifest.tsv.bgz`） | GRCh37；护士访谈＋自报，混合表型 | `data_raw/gwas/PANUKBB_DFU_1468.tsv.bgz` `7c7e2e705cdc4fbd`（含 `.tbi`） |

**协变量 / 中介（Pan-UKBB EUR 分层，GRCh37，提取自官方 `sumstats_flat_files/`，经 tabix 索引按位点提取）**

| 变量 | 表型 ID / 文件 | GCST | 样本量 | 定义 | 提取结果 |
|---|---|---|---|---|---|
| BMI | `continuous-21001-both_sexes-irnt.tsv.bgz` | GCST90018947 | 419,163 | field 21001 IRNT | `results/panukb_BMI.tsv` |
| T2D | `phecode-250.2-both_sexes.tsv.bgz` | GCST006867 | 22,768 例 / 396,181 对照 | phecode 250.2 | `results/panukb_T2D.tsv` |
| 受教育年限 | `continuous-845-both_sexes.tsv.bgz` | GCST006442 | 283,575 | field 845 | `results/panukb_EDU.tsv` |
| CRP | `biomarkers-30710-both_sexes-irnt.tsv.bgz` | GCST90029070 | 400,094 | field 30710 IRNT | `results/panukb_CRP.tsv` |
| 左手握力 | `continuous-46-both_sexes-irnt.tsv.bgz` | GCST005235 | 418,776 | field 46 IRNT | `results/panukb_GRIP.tsv` |
| 通常步速 | `continuous-924-both_sexes.tsv.bgz` | GCST011122 | 417,933 | field 924 | `results/panukb_WALK.tsv` |

**参考面板**：1000 Genomes Phase 3 EUR（503 名无亲缘个体，GRCh37），目标位点 plink2 bfile 面板位于 `data_raw/gwas/ld1000g/`（`1000g_eur_targets.bed/.bim/.fam`）。

**endpoint / codelist 口径说明**：FinnGen 汇总统计以官方 `phenocode`（`DM_PERIPHATHERO`、`DM_POLYNEURO`）唯一标识 endpoint，病例/对照数取自官方 R7/R9 manifest 而非二次文献；ICD-8/9/10 逐条 codelist 明细未在本次本地归档中下载，投稿时须指向 FinnGen 官方 endpoint 文档（`https://finngen.gitbook.io/documentation/`）对应版本。未使用 FinnGen `ukbb_meta/` 荟萃版本。二次文献 PMID 37989345 Table 1 将 DPAD 病例数排印为「111 970」，已按官方 manifest 纠正为 11,197，不纳入归档数据源。

## 2 分析代码版本（SHA-256 前 16 位）

| 文件 | 用途 | SHA-256 前 16 位 |
|---|---|---|
| `analysis_open/00_config_open.R` | 全局配置主源 | `0b91949aabc377f8` |
| `手稿B/00_config_open_MR段.R` | 文章 B 配置摘录（37–50 行） | `87fa8b50d2233291` |
| `analysis_open/06_mr_two_sample.R` | 生产 R 脚本主源（MR 全流程与条件 F） | `d5eada50cb2767ac` |
| `手稿B/06_mr_two_sample.R` | 生产 R 脚本副本（与主源逐字节一致） | `d5eada50cb2767ac` |
| `data_raw/gwas/mr_core.py` | Python 等价 MR 核心 | `161ea98e04908d09` |
| `data_raw/gwas/run_mr_analysis.py` | 双向 MR 主分析 | `eacdfce645fa3020` |
| `data_raw/gwas/mvmr_core.py` | MVMR 与条件 F 核心 | `6eb62d9d3f99f784` |
| `data_raw/gwas/run_mvmr.py` | MVMR、中介与敏感性 | `5e29459b8a4e3fe2` |
| `data_raw/gwas/extract_dfu_panukb.py` | DFU 表型位点提取 | `7610c4e418192b22` |
| `data_raw/gwas/run_dfu_exploratory.py` | DFU 探索性 MR | `702113501f93955b` |
| `data_raw/gwas/verify_mr_in_R.R` | R 4.4.3 官方包独立复核 | `3a05181d2ab1fe3f` |
| `data_raw/gwas/verify_dfu_in_R.R` | DFU 的 R 官方包复核 | `de6cd37d66e2ea34` |
| `data_raw/gwas/build_1000g_eur_plink.py` | 1000G EUR 目标面板构建 | `88b51711de04f14e` |
| `data_raw/gwas/run_strict_ld_sensitivity.py` | 严格 LD 剪枝敏感性 | `f6341c2cf0a748f3` |
| `data_raw/gwas/make_mr_figures.py` | 图 1–3 生成 | `db9534e8cff62895` |
| `data_raw/gwas/extract_panukb.py` | Pan-UKBB 协变量/中介提取 | `ebe33ef2fa7fc1e7` |
| `data_raw/gwas/extract_fi_grch37.py` | FI 工具 GRCh38→GRCh37 映射 | `65e8d5b2aab2b634` |
| `data_raw/gwas/bgzf_tabix.py` | BGZF/tabix 读取 | `54833b254fd1c4cb` |
| `data_raw/gwas/patch_steiger.py` | Steiger 方向检验补丁 | `5cf243e54f7e57c8` |

## 3 结果、工具与图形归档

| 文件 | 内容 | SHA-256 前 16 位 |
|---|---|---|
| `data_raw/gwas/results/mr_results.json` | 四方向双向 MR 主结果 | `7a117f1b1705df82` |
| `data_raw/gwas/results/r_verification.json` | R 4.4.3 官方复核（表 2 权威值） | `d3a29b1decdb8e80` |
| `data_raw/gwas/results/mvmr_mediation_results.json` | MVMR、条件 F 与两步中介 | `a9987f4c8d49502d` |
| `data_raw/gwas/results/strict_ld_sensitivity.json` | 1000G EUR 严格 LD 敏感性 | `e76ecb53df661232` |
| `data_raw/gwas/results/dfu_exploratory_mr.json` | DFU 探索性 MR（Python） | `5af1de0baea0b2ac` |
| `data_raw/gwas/results/r_dfu_verification.json` | DFU 探索性 MR（R 官方复核，表 4 权威值） | `88e1f9bd8b31c7f5` |
| `data_raw/gwas/results/panukb_meta.json` | 六个 Pan-UKBB 表型元数据与 14 个 FI 位点 GRCh37 坐标 | `f50fc8518260a4ef` |
| `data_raw/gwas/results/fi_instruments.tsv` | 14 个正向 FI 工具表 | `8afeea869e99acb7` |
| `data_raw/gwas/results/panukb_DFU.tsv` | DFU 14/14 位点提取结果 | `5aed5d20b6ce3f0f` |
| `手稿B/figures/fig1_scatter_fi_dpad.png` | 图 1（SNP 效应散点与 IVW 拟合） | `5b384030cd3d130b` |
| `手稿B/figures/fig2_leave_one_out.png` | 图 2（FI→DPAD 留一法） | `64cb19d3e2bae072` |
| `手稿B/figures/fig3_mvmr_mediation.png` | 图 3（MVMR 与中介） | `753c5549f1517ac1` |

## 4 环境与复现顺序

- **Python**：3.13.14（numpy、pandas、scipy、matplotlib）；**R**：4.4.3（TwoSampleMR 0.7.10、MRPRESSO 1.0、MendelianRandomization 0.10.0、mRnd `results_binary`）；**PLINK**：plink2 v2.0.0-b.1-dev。
- **复现顺序**：`download_gwas.py` / `download_fi_chunked.py` / `download_covariates.py` → `extract_fi_grch37.py`、`build_1000g_eur_plink.py` → `run_mr_analysis.py` → `run_mvmr.py` → `run_strict_ld_sensitivity.py` → `extract_dfu_panukb.py` → `run_dfu_exploratory.py` → `verify_mr_in_R.R`、`verify_dfu_in_R.R`、`analysis_open/06_mr_two_sample.R` → `make_mr_figures.py`。
- **坐标与完整性**：原始 GWAS 文件均经 gzip/校验和完整性核验；GRCh37/GRCh38 位点转换经 Ensembl REST 与 UCSC hg19 `dbSnp155Common` 完成，转换记录见 `data_raw/gwas/results/liftover_37to38.json` 与 `results/fi_instruments_grch37.tsv`。
- **归档状态**：以上表型 ID、endpoint 版本、代码与结果文件已全部锁定；投稿时作为补充材料打包，并附本清单与 `手稿B_降AI味检查报告.md`。剩余非归档事项仅为英文母语编辑最终文字润色。
