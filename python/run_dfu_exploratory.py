## run_dfu_exploratory.py —— FI→DFU 探索性 MR（Pan-UKBB categorical-20002-both_sexes-1468）
## DFU 表型：diabetic neuropathy/ulcers，EUR 130 例 / 420,343 对照，GRCh37
## 仅作探索性核验：与 FI GWAS 共享 UKB 样本（重叠上限 93.94%），不纳入 FDR 校正、不作主结论
import json
import os
import numpy as np
import pandas as pd
from mr_core import (mr_ivw, mr_wald, mr_egger, mr_weighted_median,
                     mr_weighted_mode, mr_steiger, mRnd_power, mr_presso_approx)

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
N_CASE, N_CTRL = 130, 420343
N_FI = 175226

fi = pd.read_csv(os.path.join(RES, "fi_instruments.tsv"), sep="\t")
dfu = pd.read_csv(os.path.join(RES, "panukb_DFU.tsv"), sep="\t")
m = dfu.set_index("rsid")

rows = []
for r in fi.itertuples():
    d = m.loc[r.rsid]
    assert d["ref"] == r.ref and d["alt"] == r.alt, f"allele mismatch at {r.rsid}"
    rows.append(dict(rsid=r.rsid, chr=r.chr, pos=r.pos, ref=r.ref, alt=r.alt,
                     beta_exp=r.beta, se_exp=r.se, pval_exp=r.pval, eaf_exp=r.eaf, F_exp=r.F,
                     beta_out=d["beta"], se_out=d["se"], pval_out=d["pval"], eaf_out=d["eaf"],
                     low_confidence=d["low_confidence"]))
harm = pd.DataFrame(rows)
harm.to_csv(os.path.join(RES, "DFU_forward_harmonised.tsv"), sep="\t", index=False)

be, se, bo, so = harm.beta_exp.values, harm.se_exp.values, harm.beta_out.values, harm.se_out.values
ivw = mr_ivw(be, bo, se, so)
egger = mr_egger(be, bo, se, so)
wm = mr_weighted_median(be, bo, se, so, nboot=1000, seed=20261226)
mode = mr_weighted_mode(be, bo, se, so, nboot=200, seed=20261226)
steig = mr_steiger(harm.pval_exp.values, harm.pval_out.values, N_FI, N_CASE + N_CTRL)
power120 = mRnd_power(N_CASE + N_CTRL, steig["r2_exp"], 1.20, 0.05, N_CASE, N_CTRL)
power_obs = mRnd_power(N_CASE + N_CTRL, steig["r2_exp"], ivw["or_"], 0.05, N_CASE, N_CTRL)
presso = mr_presso_approx(be, bo, se, so, threshold=2.0)

# 留一法与剔除 HLA 位点 rs9275160
loo = []
for i in range(len(harm)):
    k = np.arange(len(harm)) != i
    res = mr_ivw(be[k], bo[k], se[k], so[k])
    loo.append(dict(dropped=harm.rsid.iloc[i], b=res["b"], se=res["se"], pval=res["pval"],
                    or_=res["or_"], ci_low=res["ci_low"], ci_high=res["ci_high"]))
drop_hla = mr_ivw(be[harm.rsid != "rs9275160"], bo[harm.rsid != "rs9275160"],
                  se[harm.rsid != "rs9275160"], so[harm.rsid != "rs9275160"])

out = dict(
    outcome="DFU (Pan-UKBB categorical-20002-both_sexes-1468, diabetic neuropathy/ulcers, EUR)",
    ncase=N_CASE, ncontrol=N_CTRL, n_total=N_CASE + N_CTRL,
    genome_build="GRCh37",
    exposure="FI (GCST90020053, UK Biobank + Swedish TwinGene, n=175226)",
    n_instruments=len(harm),
    f_min=float(harm.F_exp.min()), f_median=float(harm.F_exp.median()),
    eaf_corr=float(np.corrcoef(harm.eaf_exp, harm.eaf_out)[0, 1]),
    all_low_confidence_false=bool((harm.low_confidence.astype(str).str.strip() == "false").all()),
    ivw=ivw, egger=egger, weighted_median=wm, weighted_mode=mode,
    steiger=steig, power_or120=power120, power_at_observed_or=power_obs,
    presso_approx=presso, leave_one_out=loo, drop_hla=drop_hla,
    overlap_note="FI GWAS includes UK Biobank; DFU is Pan-UKBB EUR; overlap upper bound 93.94% (C5). Two-sample MR assumptions are violated; exploratory only, not included in FDR family.",
)
with open(os.path.join(RES, "dfu_exploratory_mr.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)

print(json.dumps({k: out[k] for k in ["n_instruments", "f_min", "f_median", "eaf_corr",
                                      "ivw", "egger", "weighted_median", "weighted_mode",
                                      "steiger", "power_or120", "power_at_observed_or", "drop_hla"]},
                 ensure_ascii=False, indent=2))
