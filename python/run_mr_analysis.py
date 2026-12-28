## run_mr_analysis.py —— 手稿 B 双向两样本 MR 真实数据分析（Python 等价实现）
## 输入：GWAS Catalog GCST90020053 (FI) + FinnGen R7 DPAD / R9 DPN 官方汇总统计
## 输出：results/mr_results.json 与 results/mr_summary.md
import os, sys, gzip, json, csv, re
import numpy as np
import pandas as pd
from mr_core import (mr_ivw, mr_wald, mr_egger, mr_weighted_median,
                     mr_weighted_mode, mr_steiger, mRnd_power, mr_presso_approx)

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

FI_FILE = os.path.join(BASE, "FI_GCST90020053.h.tsv.gz")
OUT_FILES = {
    "DPAD": os.path.join(BASE, "FINNGEN_R7_DM_PERIPHATHERO.gz"),
    "DPN": os.path.join(BASE, "FINNGEN_R9_DM_POLYNEURO.gz"),
}
# 已核验样本量：FinnGen 官方 R7/R9 manifest（R7_manifest.tsv / R9_manifest.tsv）
# 注：PMID 37989345 Table 1 将 DPAD 病例数误排为 "111 970"（其同表 Sample=168 832 亦不自洽），
#     官方 manifest 为 11197 cases / 225597 controls，以官方数据为准。
VERIFIED_N = {
    "DPAD": (11197, 225597),
    "DPN": (1048, 374434),
}
P_THRESH = 5e-8
CLUMP_KB = 10000
PALINDROMIC_TOL = 0.01
MR_F_MIN = 10


def pick(headers, candidates):
    for c in candidates:
        if c in headers:
            return c
    low = {h.lower(): h for h in headers}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    return None


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def detect_schema(path):
    with open_text(path) as f:
        header = f.readline().rstrip("\n").split("\t")
    c = {
        "chr": pick(header, ["hm_chrom", "chromosome", "chr_id", "#chrom", "chr", "CHR", "chrom"]),
        "pos": pick(header, ["hm_pos", "base_pair_location", "pos", "POS", "position", "bp"]),
        "ref": pick(header, ["hm_other_allele", "other_allele", "ref", "REF", "reference_allele", "A2"]),
        "alt": pick(header, ["hm_effect_allele", "effect_allele", "alt", "ALT", "A1"]),
        "rsid": pick(header, ["hm_rsid", "rsids", "rsid", "RSID", "SNP", "variant_id", "id"]),
        "beta": pick(header, ["hm_beta", "beta", "BETA", "beta_nt", "effect"]),
        "se": pick(header, ["standard_error", "hm_se", "se", "SE", "sebeta", "se_beta", "stderr"]),
        "pval": pick(header, ["p_value", "pval", "p", "PVAL", "p_value_ml"]),
        "eaf": pick(header, ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "EAF", "af_alt", "af", "freq"]),
        "n": pick(header, ["n", "N", "sample_size", "nsamp"]),
        "ncase": pick(header, ["ncase", "n_cases", "N_CASE", "cases"]),
        "ncontrol": pick(header, ["ncontrol", "n_controls", "N_CONTROL", "controls"]),
    }
    return header, c


def row_to_dict(line, header):
    parts = line.rstrip("\n").split("\t")
    return dict(zip(header, parts))


def to_float(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def clump_by_distance(df, kb=CLUMP_KB):
    """按 10 Mb 窗口聚类，保留最小 P 位点（LD 剪枝的距离近似，正式 r² 剪枝待 1000G 面板）。"""
    df = df.copy()
    df["pval"] = df["pval"].astype(float)
    df["chr_sort"] = df["chr"].astype(str).str.replace("chr", "", case=False)
    df = df.sort_values(["pval", "chr_sort", "pos"]).reset_index(drop=True)
    chosen, seen = [], []
    for i, r in df.iterrows():
        conflict = any((c[0] == r["chr_sort"] and abs(c[1] - r["pos"]) <= kb * 1000) for c in seen)
        if not conflict:
            seen.append((r["chr_sort"], r["pos"]))
            chosen.append(i)
    return df.loc[chosen].drop(columns=["chr_sort"]).reset_index(drop=True)


def extract_fi_significant():
    header, c = detect_schema(FI_FILE)
    print("FI schema:", c, flush=True)
    rows = []
    with open_text(FI_FILE) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            p = to_float(d.get(c["pval"]))
            if np.isfinite(p) and p < P_THRESH:
                try:
                    pos = int(float(d[c["pos"]]))
                except (TypeError, ValueError):
                    continue
                rows.append({
                    "chr": str(d[c["chr"]]), "pos": pos,
                    "ref": d[c["ref"]], "alt": d[c["alt"]],
                    "rsid": d[c["rsid"]], "beta": to_float(d[c["beta"]]),
                    "se": to_float(d[c["se"]]), "pval": p,
                    "eaf": to_float(d[c["eaf"]]) if c["eaf"] else np.nan,
                    "n": to_float(d[c["n"]]) if c["n"] else np.nan,
                })
    df = pd.DataFrame(rows).dropna(subset=["beta", "se", "pval"])
    df["F"] = (df["beta"] / df["se"]) ** 2
    df = clump_by_distance(df)
    print(f"FI significant SNPs: raw={len(rows)}, after distance clumping={len(df)}", flush=True)
    print(df[["rsid", "chr", "pos", "beta", "se", "pval", "eaf", "F"]].to_string(index=False), flush=True)
    df.to_csv(os.path.join(RES, "fi_instruments.tsv"), sep="\t", index=False)
    return header, c, df


def extract_outcome(path, target_keys=None, also_significant=False, label=None):
    header, c = detect_schema(path)
    print(os.path.basename(path), "schema:", c, flush=True)
    hits, sig = [], []
    ncase = ncontrol = None
    if label in VERIFIED_N:
        ncase, ncontrol = VERIFIED_N[label]
    with open_text(path) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            if c["ncase"] and ncase is None:
                ncase = to_float(d[c["ncase"]])
                ncontrol = to_float(d[c["ncontrol"]]) if c["ncontrol"] else np.nan
            rs = str(d[c["rsid"]]).split(",")[0]
            try:
                pos = int(float(d[c["pos"]]))
            except (TypeError, ValueError):
                continue
            key = (rs, f"{d[c['chr']]}:{pos}")
            p = to_float(d[c["pval"]])
            need = bool(target_keys and (key[0] in target_keys or key[1] in target_keys))
            if not need and also_significant and np.isfinite(p) and p < P_THRESH:
                need = True
            if need:
                rec = {
                    "chr": str(d[c["chr"]]), "pos": pos,
                    "ref": d[c["ref"]], "alt": d[c["alt"]], "rsid": rs,
                    "beta": to_float(d[c["beta"]]), "se": to_float(d[c["se"]]),
                    "pval": p,
                    "eaf": to_float(d[c["eaf"]]) if c["eaf"] else np.nan,
                    "ncase": ncase, "ncontrol": ncontrol,
                }
                hits.append(rec)
                if also_significant and np.isfinite(p) and p < P_THRESH:
                    sig.append(rec)
    df = pd.DataFrame(hits)
    sig_df = pd.DataFrame(sig)
    if len(sig_df):
        sig_df["F"] = (sig_df["beta"] / sig_df["se"]) ** 2
        sig_df = clump_by_distance(sig_df)
    print(f"  ncase={ncase}, ncontrol={ncontrol}, matched={len(df)}, significant={len(sig_df)}", flush=True)
    return df, sig_df, ncase, ncontrol


def extract_fi_by_keys(keys):
    header, c = detect_schema(FI_FILE)
    rows = []
    with open_text(FI_FILE) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            try:
                pos = int(float(d[c["pos"]]))
            except (TypeError, ValueError):
                continue
            key = (str(d[c["rsid"]]), f"{d[c['chr']]}:{pos}")
            if key[0] in keys or key[1] in keys:
                rows.append({
                    "chr": str(d[c["chr"]]), "pos": int(float(d[c["pos"]])),
                    "ref": d[c["ref"]], "alt": d[c["alt"]], "rsid": d[c["rsid"]],
                    "beta": to_float(d[c["beta"]]), "se": to_float(d[c["se"]]),
                    "pval": to_float(d[c["pval"]]),
                    "eaf": to_float(d[c["eaf"]]) if c["eaf"] else np.nan,
                    "n": to_float(d[c["n"]]) if c["n"] else np.nan,
                })
    return pd.DataFrame(rows)


def harmonise(exp_df, out_df, direction="forward"):
    """以暴露效应等位基因（alt）为准对齐；输出协调后的 SNP 级表。"""
    exp_df = exp_df.dropna(subset=["beta", "se", "pval"]).copy()
    out_df = out_df.dropna(subset=["beta", "se", "pval"]).copy()
    exp_df["key"] = exp_df["chr"].astype(str) + ":" + exp_df["pos"].astype(str)
    out_df["key"] = out_df["chr"].astype(str) + ":" + out_df["pos"].astype(str)
    merged = pd.merge(exp_df, out_df, on="key", suffixes=("_e", "_o"), how="inner")
    recs, dropped = [], {"allele_mismatch": 0, "palindromic": 0, "missing_eaf": 0}
    for _, r in merged.iterrows():
        ea_e, oa_e = str(r["alt_e"]).upper(), str(r["ref_e"]).upper()
        ea_o, oa_o = str(r["alt_o"]).upper(), str(r["ref_o"]).upper()
        if {ea_e, oa_e} != {ea_o, oa_o}:
            dropped["allele_mismatch"] += 1
            continue
        pal = {ea_e, oa_e} in ({"A", "T"}, {"C", "G"})
        eaf_e, eaf_o = r["eaf_e"], r["eaf_o"]
        if pal and (pd.isna(eaf_e) or pd.isna(eaf_o) or abs(eaf_e - 0.5) < PALINDROMIC_TOL):
            dropped["palindromic"] += 1
            continue
        flip = ea_e != ea_o
        b_o = -r["beta_o"] if flip else r["beta_o"]
        eaf_o = 1 - eaf_o if (flip and pd.notna(eaf_o)) else eaf_o
        recs.append({
            "rsid": str(r["rsid_e"]), "locus": r["key"],
            "chr": r["chr_e"], "pos": r["pos_e"],
            "ea": ea_e, "oa": oa_e,
            "beta_exp": r["beta_e"], "se_exp": r["se_e"], "pval_exp": r["pval_e"], "eaf_exp": eaf_e,
            "beta_out": b_o, "se_out": r["se_o"], "pval_out": r["pval_o"], "eaf_out": eaf_o,
            "ncase_o": r.get("ncase_o", np.nan), "ncontrol_o": r.get("ncontrol_o", np.nan),
        })
    out = pd.DataFrame(recs)
    if len(out):
        out["F"] = (out["beta_exp"] / out["se_exp"]) ** 2
    return out, dropped


def run_mr(dat, exp_n, ncase, ncontrol, label, direction, n_outcome=None):
    if len(dat) == 0:
        return dict(label=label, direction=direction, feasible=False, reason="协调后无可用 SNP")
    b_e, b_o = dat["beta_exp"].values, dat["beta_out"].values
    se_e, se_o = dat["se_exp"].values, dat["se_out"].values
    res = dict(label=label, direction=direction, feasible=True, n_snps=len(dat),
               f_min=float(dat["F"].min()), f_median=float(dat["F"].median()),
               weak_instrument=bool((dat["F"] < MR_F_MIN).any()),
               r2_total=float(np.sum((b_e / se_e) ** 2 / (exp_n - 2 + (b_e / se_e) ** 2))))
    if len(dat) == 1:
        res["wald"] = mr_wald(b_e, b_o, se_e, se_o)
        res["ivw"] = res["wald"]
    else:
        res["ivw"] = mr_ivw(b_e, b_o, se_e, se_o)
        res["egger"] = mr_egger(b_e, b_o, se_e, se_o)
        res["weighted_median"] = mr_weighted_median(b_e, b_o, se_e, se_o)
        res["weighted_mode"] = mr_weighted_mode(b_e, b_o, se_e, se_o)
        res["mr_presso_approx"] = mr_presso_approx(b_e, b_o, se_e, se_o)
        loo = []
        for i in range(len(dat)):
            m = np.arange(len(dat)) != i
            val = mr_ivw(b_e[m], b_o[m], se_e[m], se_o[m])
            loo.append(None if val is None else dict(dropped=dat["rsid"].iloc[i], **val))
        res["leave_one_out"] = loo
    res["limited_instruments"] = bool(len(dat) <= 3)
    is_reverse = "-> FI" in direction
    # 正向结局为二分类（ncase+ncontrol），反向结局为连续 FI（n_outcome=175226）
    n_out = n_outcome if n_outcome is not None else (
        (ncase + ncontrol) if (pd.notna(ncase) and pd.notna(ncontrol)) else exp_n)
    res["steiger"] = mr_steiger(dat["pval_exp"].values, dat["pval_out"].values, exp_n, n_out)
    res["power_or120"] = None if is_reverse else mRnd_power(
        n_out, res["steiger"]["r2_exp"], 1.20, 0.05, ncase, ncontrol)
    if is_reverse:
        res["scale_note"] = "反向 MR 暴露为二分类 log(OR)，F/R²/Steiger 与 mRnd 均按连续近似报告，仅作方向性参考"
    return res


def main():
    print("=== 1. FI GWAS ===", flush=True)
    fi_header, fi_c, fi_sig = extract_fi_significant()
    fi_n = float(fi_sig["n"].dropna().median()) if "n" in fi_sig and fi_sig["n"].notna().any() else 175226.0
    fi_keys = set(fi_sig["rsid"].astype(str)) | set(
        (f"{r.chr}:{r.pos}" for r in fi_sig.itertuples()))
    results = {"fi_n": fi_n, "fi_instruments": fi_sig.to_dict(orient="records"), "analyses": []}

    for label, path in OUT_FILES.items():
        if not os.path.exists(path) or os.path.getsize(path) < 1000:
            print(f"=== 2. {label} SKIP (not ready) ===", flush=True)
            continue
        print(f"=== 2. {label} ===", flush=True)
        try:
            out_matched, out_sig, ncase, ncontrol = extract_outcome(
                path, fi_keys, also_significant=True, label=label)
        except EOFError:
            print(f"=== 2. {label} SKIP (download incomplete) ===", flush=True)
            continue
        # 正向 MR
        fwd, drop_fwd = harmonise(fi_sig, out_matched, "forward")
        print(f"  harmonised forward: n={len(fwd)}, dropped={drop_fwd}", flush=True)
        if len(fwd):
            fwd.to_csv(os.path.join(RES, f"{label}_forward_harmonised.tsv"), sep="\t", index=False)
        results["analyses"].append(run_mr(fwd, fi_n, ncase, ncontrol, label, "FI -> " + label))
        # 反向 MR
        rev_keys = set(out_sig["rsid"].astype(str)) | set(
            (f"{r.chr}:{r.pos}" for r in out_sig.itertuples()))
        if len(out_sig) == 0:
            results["analyses"].append(dict(label=label, direction=label + " -> FI",
                                            feasible=False, reason="结局 GWAS 无 P<5e-8 独立位点"))
            continue
        fi_rev = extract_fi_by_keys(rev_keys)
        rev, drop_rev = harmonise(out_sig, fi_rev, "reverse")
        print(f"  harmonised reverse: n={len(rev)}, dropped={drop_rev}", flush=True)
        if len(rev):
            rev.to_csv(os.path.join(RES, f"{label}_reverse_harmonised.tsv"), sep="\t", index=False)
        results["analyses"].append(run_mr(rev, ncase + ncontrol, fi_n, None, label, label + " -> FI",
                                          n_outcome=fi_n))
        results.setdefault("outcome_meta", {})[label] = dict(
            ncase=ncase, ncontrol=ncontrol, reverse_sig_snps=int(len(out_sig)))
        out_sig.to_csv(os.path.join(RES, f"{label}_reverse_instruments.tsv"), sep="\t", index=False)

    with open(os.path.join(RES, "mr_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2, default=str)
    print("=== DONE: results/mr_results.json ===", flush=True)


if __name__ == "__main__":
    main()
