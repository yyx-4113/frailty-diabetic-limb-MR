## run_strict_ld_sensitivity.py
## 以 1000G EUR plink2 严格 LD 剪枝（r2<0.001, 10 Mb）得到的 37 个独立 FI 位点
## 复核 FI->DPAD / FI->DPN 主效应，与距离聚类 14 位点主分析对照。
import os, json
import numpy as np
import pandas as pd
from run_mr_analysis import (OUT_FILES, VERIFIED_N, extract_outcome,
                             harmonise, run_mr, RES)
from mr_core import mr_ivw

HERE = os.path.dirname(os.path.abspath(__file__))
LD = os.path.join(HERE, "ld1000g")


def main():
    cl = pd.read_csv(os.path.join(LD, "fi_p5e8_strict.clumps"), sep="\t")
    fi37 = pd.read_csv(os.path.join(LD, "fi_p5e8_grch37.tsv"), sep="\t")
    fi37 = fi37[fi37["chr37"].notna() & fi37["pos37"].notna()].copy()
    fi37["chr37"] = fi37["chr37"].astype(str).str.replace(".0", "", regex=False)
    fi37["pos37"] = fi37["pos37"].astype(int)
    sub = fi37[fi37["rsid"].isin(set(cl["ID"]))].copy()
    # FI 与 FinnGen 结局均为 GRCh38；以 hm_chrom/hm_pos 作为协调键
    sub["hm_chrom"] = sub["hm_chrom"].astype(str).str.replace("chr", "", regex=False)
    sub["hm_pos"] = sub["hm_pos"].astype(int)
    exp = pd.DataFrame({
        "chr": sub["hm_chrom"], "pos": sub["hm_pos"],
        "ref": sub["hm_other_allele"], "alt": sub["hm_effect_allele"],
        "rsid": sub["rsid"], "beta": sub["hm_beta"], "se": sub["standard_error"],
        "pval": sub["p_value"], "eaf": sub["hm_effect_allele_frequency"],
        "n": 175226.0,
    }).reset_index(drop=True)
    exp["F"] = (exp["beta"] / exp["se"]) ** 2
    keys = set(exp["rsid"].astype(str)) | set(
        (r["chr"] + ":" + str(r["pos"])) for _, r in exp.iterrows())
    print("strict LD instruments:", len(exp), "F min", round(exp["F"].min(), 2), flush=True)
    out = {"instrument_set": "1000G EUR plink2 --clump r2<0.001, 10 Mb, --clump-p2 1",
           "n_instruments": int(len(exp)), "f_min": float(exp["F"].min()),
           "instruments": exp.to_dict(orient="records"), "analyses": {}}
    for label, path in OUT_FILES.items():
        ncase, ncontrol = VERIFIED_N[label]
        out_matched, _, _, _ = extract_outcome(path, keys, also_significant=False, label=label)
        dat, drop = harmonise(exp, out_matched, "forward")
        print(f"  {label}: harmonised={len(dat)} dropped={drop}", flush=True)
        if len(dat) == 0:
            continue
        res = run_mr(dat, 175226.0, ncase, ncontrol, label, "FI -> " + label)
        # 剔除 HLA 主位点 rs9275160
        sub_no_hla = dat[dat["rsid"] != "rs9275160"]
        no_hla = mr_ivw(sub_no_hla["beta_exp"].values, sub_no_hla["beta_out"].values,
                        sub_no_hla["se_exp"].values, sub_no_hla["se_out"].values)
        out["analyses"][label] = {
            "n_snps": int(len(dat)),
            "ivw": res["ivw"], "egger_p": res["egger"]["pval"] if "egger" in res else None,
            "egger_intercept_p": res["egger"]["intercept_pval"] if res.get("egger") else None,
            "weighted_median": res.get("weighted_median"),
            "Q_p": res["ivw"]["Q_pval"] if "Q_pval" in res["ivw"] else None,
            "presso": res.get("mr_presso_approx"),
            "drop_hla": no_hla,
        }
    with open(os.path.join(RES, "strict_ld_sensitivity.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=str)
    print("WROTE results/strict_ld_sensitivity.json", flush=True)
    for k, v in out["analyses"].items():
        print(k, "n", v["n_snps"], "IVW", v["ivw"], "dropHLA", v["drop_hla"], flush=True)


if __name__ == "__main__":
    main()
