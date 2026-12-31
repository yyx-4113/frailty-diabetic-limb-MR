# Frailty index and diabetic lower-limb complications: bidirectional Mendelian randomization with HLA regional colocalization

Reproducible analysis code (`coloc/` added in v4.0 for HLA-DQB1/DRB1 regional colocalization and 1000G EUR pairwise LD), harmonised instrument tables, verified numerical outputs and figures for the manuscript *"Shared HLA architecture without variant-level colocalization explains the genetic relation between frailty index and diabetic lower-limb complications: bidirectional Mendelian randomization with regional colocalization"* (reported according to STROBE-MR). No individual-level data are included.

## v4.0 regional colocalization

`coloc/run_coloc.py` reproduces Wakefield/coloc posterior probabilities across 6,681 harmonised HLA variants (±500 kb of rs9275160; PP.H3=0.99999997, PP.H4=3.03×10⁻⁸), the dual-associated variant rs9273344 and the 1000G EUR pairwise LD among rs9275160, rs9273344 and rs9273364 (r²=0.093–0.111). Outputs: `coloc/coloc_results.json`, `coloc/coloc_ld.json`, `coloc/make_coloc_figure.py`, `figures/fig4_colocalization_hla.png`.

## Data sources (public summary statistics only)

| Role | Dataset / identifier | Verified sample size |
|---|---|---|
| Exposure | GWAS Catalog `GCST90020053`, frailty index (UK Biobank + Swedish TwinGene), GRCh38 | n=175,226; 14 genome-wide significant loci; SNP h²=11% |
| Primary outcome | FinnGen R7 `DM_PERIPHATHERO` (diabetic peripheral arterial disease, DPAD), `finngen-public-data-r7/summary_stats/finngen_R7_DM_PERIPHATHERO.gz` | 11,197 cases / 225,597 controls (official R7 manifest) |
| Secondary outcome | FinnGen R9 `DM_POLYNEURO` (diabetic polyneuropathy, DPN), `finngen-public-data-r9/summary_stats/finngen_R9_DM_POLYNEURO.gz` | 1,048 cases / 374,434 controls (official R9 manifest) |
| Exploratory outcome | Pan-UKBB EUR `categorical-20002-both_sexes-1468.tsv.bgz` (UKB field 20002 code 1468, "diabetic neuropathy/ulcers") | 130 cases / 420,343 controls |
| Covariates / mediators | Pan-UKBB EUR: BMI (field 21001 IRNT), T2D (phecode 250.2), years of education (field 845), CRP (field 30710 IRNT), left-hand grip strength (field 46 IRNT), usual walking pace (field 924) | See `results/panukb_meta.json` |
| LD reference | 1000 Genomes Phase 3 EUR (503 unrelated individuals, GRCh37), plink2 bfile built locally | — |

**Sample-size correction note.** Table 1 of Yin et al. (2023, PMID 37989345) prints the DPAD row verbatim as `Diabetic peripheral atherosclerosis EUR 2021 111970 22559`, conflicting with the official FinnGen R7 manifest (11,197 cases / 225,597 controls). All formal power and Steiger calculations here use the official manifest values.

## Repository contents

- `00_config_open.R` — standalone MR configuration extracted from the project's two-article config (manuscript B section only).
- `06_mr_two_sample.R` — production R script: bidirectional two-sample MR, robustness diagnostics, Steiger directionality, mRnd `results_binary` power, MVMR conditional F (Sanderson two-sample), and two-step mediation; requires `TwoSampleMR` 0.7.10, `MRPRESSO` 1.0, `MendelianRandomization` 0.10.0 and mRnd.
- `python/` — equivalent Python implementation and data-acquisition / extraction / figure-generation scripts (`mr_core.py`, `run_mr_analysis.py`, `mvmr_core.py`, `run_mvmr.py`, `extract_dfu_panukb.py`, `run_dfu_exploratory.py`, `build_1000g_eur_plink.py`, `run_strict_ld_sensitivity.py`, `make_mr_figures.py`, and supporting utilities).
- `R/` — R verification scripts (`verify_mr_in_R.R`, `verify_dfu_in_R.R`, `mrnd_functions.R`, etc.).
- `results/` — harmonised instrument tables, MVMR dataset, Pan-UKBB extracted locus tables, and all result JSON files (`mr_results.json`, `r_verification.json`, `mvmr_mediation_results.json`, `strict_ld_sensitivity.json`, `dfu_exploratory_mr.json`, `r_dfu_verification.json`, `panukb_meta.json`).
- `figures/` — Fig. 1 (FI–DPAD scatter/IVW fit), Fig. 2 (leave-one-out), Fig. 3 (MVMR/mediation overview), plotted with matplotlib from verified summary statistics (no generative AI images).
- `docs/local_archive_manifest.md` — SHA-256 manifest of the full local analysis archive, including raw GWAS files that are **not** redistributed here (they remain available from their original providers).
- `checksums.sha256` — SHA-256 checksums of all files in this repository.

## Reproduction overview

1. Download the official GWAS summary statistics listed above and the FinnGen R7/R9 manifests; place them under a local data directory as expected by the extraction scripts.
2. Apply 10 Mb distance clumping at P<5×10⁻⁸ to obtain 14 FI instruments; run strict LD clumping with 1000G EUR plink2 (`--clump-r2 0.001 --clump-kb 10000 --clump-p2 1`).
3. Run `python/run_mr_analysis.py` (bidirectional MR, robustness, Steiger, mRnd power, BH FDR), `python/run_mvmr.py` (62-instrument MVMR and two-step mediation), `python/run_strict_ld_sensitivity.py`, and `python/run_dfu_exploratory.py`.
4. Independently replicate primary estimates in R 4.4.3 via `verify_mr_in_R.R` and `verify_dfu_in_R.R`, with `06_mr_two_sample.R` providing the production implementation.
5. Regenerate figures with `python/make_mr_figures.py`.

## Key results and interpretive boundary

FI→DPAD IVW OR=1.690 (95% CI 1.073–2.661, P=0.0235, BH q=0.0391) with only 21.11% mRnd power at OR=1.20; excluding the HLA locus rs9275160 yields P=0.193. Reverse DPAD→FI β=0.0554 (0.0311–0.0797, P=7.9×10⁻⁶), with Steiger supporting both directions separately. FI→DPN OR=6.799 (6.53% power) and exploratory FI→DFU-related self-reported phenotype OR=46.86 (5.19% power; UKB overlap upper bound 93.94%) are hypothesis-generating only. MVMR FI β=0.0859 (P=0.816; conditional F=3.27). Because of low power, HLA dependence, two-sample overlap in exploratory analyses and bidirectional uncertainty, the findings **do not establish a unidirectional causal effect**; shared genetic architecture or horizontal pleiotropy is the most conservative interpretation.

## Licence and citation

Analysis code is released under the MIT Licence (see `LICENSE`). GWAS summary statistics remain subject to the terms of GWAS Catalog, FinnGen, Pan-UKBB / UK Biobank and the 1000 Genomes Project; this repository redistributes only derived, aggregate results and code.
