## run_mvmr.py —— 手稿 B 的 MVMR、两步中介与阈值敏感性分析（真实数据）
## 坐标约定：FI GWAS 与 FinnGen 结局为 GRCh38；Pan-UKBB 及其工具候选为 GRCh37；
## 通过 Ensembl 坐标转换把 GRCh37 工具映射至 GRCh38 结局，跨构建不直接按坐标匹配。
import os, json, time, requests
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from mr_core import mr_ivw, mr_egger, mr_weighted_median, mr_weighted_mode, mr_presso_approx
from mvmr_core import mv_ivw, conditional_f, mv_egger, indirect_delta
from run_mr_analysis import (detect_schema, open_text, row_to_dict, to_float, clump_by_distance,
                             OUT_FILES, CLUMP_KB)

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
P_MVMR = 5e-8
R2_LD_MAX = 0.001
LIFT_FILE = os.path.join(RES, "liftover_37to38.json")


def load_lift():
    if os.path.exists(LIFT_FILE):
        return json.load(open(LIFT_FILE, encoding="utf-8"))
    return {}


def save_lift(d):
    json.dump(d, open(LIFT_FILE, "w", encoding="utf-8"), ensure_ascii=False, indent=0)


def lift_one(key, cache):
    k = f"{key[0]}:{key[1]}"
    if k in cache:
        return key, (tuple(cache[k]) if cache[k] else None)
    ch, pos = key
    for attempt in range(3):
        try:
            r = requests.get(f"https://rest.ensembl.org/map/human/GRCh37/{ch}:{pos}-{pos}/GRCh38",
                             headers={"Content-Type": "application/json"}, timeout=20)
            if r.ok:
                mp = r.json().get("mappings", [])
                if len(mp) == 1:
                    m = mp[0]["mapped"]
                    if m.get("seq_region_name"):
                        return key, (str(m["seq_region_name"]), int(m["start"]))
                return key, None
        except Exception:
            pass
        time.sleep(0.5 + attempt)
    return key, None


def lift_over_many(keys):
    keys = sorted(set(keys))
    cache = load_lift()
    todo = [k for k in keys if f"{k[0]}:{k[1]}" not in cache]
    if todo:
        with ThreadPoolExecutor(max_workers=6) as ex:
            for f in as_completed([ex.submit(lift_one, k, cache) for k in todo]):
                k, v = f.result()
                cache[f"{k[0]}:{k[1]}"] = list(v) if v else None
        save_lift(cache)
    return {k: (tuple(cache[f"{k[0]}:{k[1]}"]) if cache[f"{k[0]}:{k[1]}"] else None) for k in keys}


def extract_outcome_by_keys(path, keys):
    header, c = detect_schema(path)
    hits = {}
    with open_text(path) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            try:
                pos = int(float(d[c["pos"]]))
            except (TypeError, ValueError):
                continue
            ch = str(d[c["chr"]]).replace("chr", "")
            if (ch, pos) not in keys:
                continue
            beta, se = to_float(d[c["beta"]]), to_float(d[c["se"]])
            p = to_float(d[c["pval"]])
            if not (np.isfinite(beta) and np.isfinite(se) and np.isfinite(p)):
                continue
            hits[(ch, pos)] = dict(chr=ch, pos=pos, rsid=f"{ch}:{pos}",
                                   ref=str(d[c["ref"]]).upper(), alt=str(d[c["alt"]]).upper(),
                                   beta=beta, se=se, pval=p,
                                   eaf=to_float(d[c["eaf"]]) if c["eaf"] else np.nan)
    return hits


def extract_fi_by_keys(keys):
    """从 FI 全基因组汇总统计提取指定 GRCh38 位点的效应（不限显著性）。"""
    path = os.path.join(BASE, "FI_GCST90020053.h.tsv.gz")
    header, c = detect_schema(path)
    hits = {}
    with open_text(path) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            try:
                pos = int(float(d[c["pos"]]))
            except (TypeError, ValueError):
                continue
            ch = str(d[c["chr"]]).replace("chr", "")
            if (ch, pos) not in keys:
                continue
            beta, se = to_float(d[c["beta"]]), to_float(d[c["se"]])
            p = to_float(d[c["pval"]])
            if not (np.isfinite(beta) and np.isfinite(se) and np.isfinite(p)):
                continue
            hits[(ch, pos)] = dict(ref=str(d[c["ref"]]).upper(), alt=str(d[c["alt"]]).upper(),
                                   beta=beta, se=se, pval=p,
                                   eaf=to_float(d[c["eaf"]]) if c["eaf"] else np.nan)
    return hits


def align_pair(src, dst, canonical):
    c_ref, c_alt = canonical
    out = {}
    for name, rec in [("src", src), ("dst", dst)]:
        if rec is None:
            return None
        a1, a2 = str(rec["alt"]).upper(), str(rec["ref"]).upper()
        if {a1, a2} != {c_alt, c_ref}:
            return None
        flip = a1 != c_alt
        beta = -rec["beta"] if flip else rec["beta"]
        eaf = (1 - rec["eaf"]) if (flip and pd.notna(rec.get("eaf"))) else rec.get("eaf")
        out[name] = dict(beta=beta, se=rec["se"], pval=rec["pval"], eaf=eaf)
    return out


def panukb_signals(tag, p_thresh=P_MVMR):
    df = pd.read_csv(os.path.join(RES, f"panukb_{tag}.tsv"), sep="\t")
    df["chr"] = df["chr"].astype(str).replace("chr", "", regex=False)
    df = df[df["beta"].notna() & df["se"].notna()].copy()
    df["F"] = (df["beta"] / df["se"]) ** 2
    sig = clump_by_distance(df[df["pval"] < p_thresh].copy(), CLUMP_KB).reset_index(drop=True)
    lut = {(r.chr, int(r.pos)): dict(ref=str(r.ref).upper(), alt=str(r.alt).upper(),
                                     beta=r.beta, se=r.se, pval=r.pval, eaf=r.eaf, F=r.F)
           for r in df.itertuples()}
    return lut, sig


def load_fi(p_thresh=5e-8):
    header, c = detect_schema(os.path.join(BASE, "FI_GCST90020053.h.tsv.gz"))
    rows = []
    with open_text(os.path.join(BASE, "FI_GCST90020053.h.tsv.gz")) as f:
        f.readline()
        for line in f:
            if len(line) > 2000:
                continue
            d = row_to_dict(line, header)
            p = to_float(d.get(c["pval"]))
            if not (np.isfinite(p) and p < p_thresh):
                continue
            try:
                pos = int(float(d[c["pos"]]))
            except (TypeError, ValueError):
                continue
            beta, se = to_float(d[c["beta"]]), to_float(d[c["se"]])
            rows.append(dict(chr=str(d[c["chr"]]).replace("chr", ""), pos=pos,
                             ref=str(d[c["ref"]]).upper(), alt=str(d[c["alt"]]).upper(),
                             rsid=str(d[c["rsid"]]), beta=beta, se=se, pval=p,
                             eaf=to_float(d[c["eaf"]]) if c["eaf"] else np.nan))
    df = pd.DataFrame(rows).dropna(subset=["beta", "se", "pval"])
    df["F"] = (df["beta"] / df["se"]) ** 2
    return clump_by_distance(df, CLUMP_KB).reset_index(drop=True)


def ensembl_r2_locus(ch, pos1, pos2):
    try:
        r = requests.get(f"https://rest.ensembl.org/ld/human/{ch}:{pos1}/{ch}:{pos2}",
                         params={"population_name": "1000GENOMES:phase_3:EUR"},
                         headers={"Content-Type": "application/json"}, timeout=15)
        if r.ok and r.json():
            return float(r.json()[0].get("r2", 0.0))
    except Exception:
        pass
    return np.nan


def joint_clump(cand):
    """cand: list of dict(chr,pos,ref,alt,exposure,pval)，GRCh37 坐标；10Mb 距离 + 1000G EUR r²<0.001。"""
    allc = pd.DataFrame(cand).sort_values("pval").reset_index(drop=True)
    keep, seen = [], []
    for i, r in allc.iterrows():
        if not any((c[0] == r.chr and abs(c[1] - r.pos) <= CLUMP_KB * 1000) for c in seen):
            seen.append((r.chr, r.pos))
            keep.append(i)
    clumped = allc.loc[keep].reset_index(drop=True)
    drop = set()
    for i in range(len(clumped)):
        for j in range(i + 1, len(clumped)):
            a, b = clumped.iloc[i], clumped.iloc[j]
            if a["chr"] != b["chr"] or abs(a["pos"] - b["pos"]) > 1e6:
                continue
            r2 = ensembl_r2_locus(a["chr"], a["pos"], b["pos"])
            if np.isfinite(r2) and r2 >= R2_LD_MAX:
                drop.add(j if a["pval"] <= b["pval"] else i)
    return clumped.drop(index=list(drop)).reset_index(drop=True), len(drop)


def run_mvmr_analysis():
    out = dict(method_notes=("MVMR-IVW with diagonal instrument covariance (independent instruments verified by "
                             "10Mb distance clumping + Ensembl 1000G EUR r2<0.001); conditional F per Sanderson & Windmeijer 2016 (PMID 29129953) and Sanderson et al. 2019 (PMID 30535378); "
                             "GRCh37 covariate instruments lifted to GRCh38 FinnGen outcome via Ensembl"))
    fi38 = pd.read_csv(os.path.join(RES, "fi_instruments.tsv"), sep="\t")
    fi37 = pd.read_csv(os.path.join(RES, "fi_instruments_grch37.tsv"), sep="\t")
    fi37["chr37"] = fi37["chr37"].astype("string").str.replace(r"\.0$", "", regex=True)
    fi37["chr38"] = fi37["chr"].astype(str)
    fi37["pos38"] = fi37["pos"].astype(int)
    mr_res = json.load(open(os.path.join(RES, "mr_results.json"), encoding="utf-8"))
    fwd = next(a for a in mr_res["analyses"] if a["direction"] == "FI -> DPAD")
    total_b, total_se = fwd["ivw"]["b"], fwd["ivw"]["se"]
    out["total_effect"] = dict(b=total_b, se=total_se, pval=fwd["ivw"]["pval"])

    exposures = ["FI", "BMI", "T2D", "EDU"]
    sigs = {e: (None if e == "FI" else panukb_signals(e)[1]) for e in exposures}
    cand = []
    for r in fi37.itertuples():
        if pd.notna(r.pos37):
            cand.append(dict(chr=str(r.chr37), pos=int(r.pos37), ref=str(r.ref).upper(),
                             alt=str(r.alt).upper(), exposure="FI", pval=float(r.pval)))
    for e in exposures[1:]:
        for r in sigs[e].itertuples():
            cand.append(dict(chr=str(r.chr), pos=int(r.pos), ref=str(r.ref).upper(),
                             alt=str(r.alt).upper(), exposure=e, pval=float(r.pval)))
    clumped, n_ld_drop = joint_clump(cand)
    keys37 = {(str(r.chr), int(r.pos)) for r in clumped.itertuples()}
    lift = lift_over_many(keys37)
    # 中介 b 路径工具也需 lift
    med_sigs = {m: panukb_signals(m)[1] for m in ["CRP", "GRIP", "WALK"]}
    for m, sg in med_sigs.items():
        lift.update(lift_over_many({(str(r.chr), int(r.pos)) for r in sg.itertuples()}))
    keys38 = {v for v in lift.values() if v}
    dpad_hits = extract_outcome_by_keys(OUT_FILES["DPAD"], keys38)
    print(f"MVMR clumped={len(clumped)} LD_dropped={n_ld_drop} lifted={len(keys38)} DPAD_matched={len(dpad_hits)}", flush=True)

    # === 1. MVMR ===
    luts = {e: panukb_signals(e)[0] for e in exposures[1:]}
    fi37_map = {(str(r.chr37), int(r.pos37)): (str(r.chr38), int(r.pos38))
                for r in fi37.itertuples() if pd.notna(r.pos37)}
    fi_all = extract_fi_by_keys(keys38 | set(fi37_map.values()))
    print(f"FI full-GWAS lookup at union instruments: {len(fi_all)}/{len(keys38)}", flush=True)
    records, drop_reasons = [], {"no_lift": 0, "no_dpad": 0, "exp_missing_or_allele": {e: 0 for e in exposures}}
    for r in clumped.itertuples():
        key37 = (str(r.chr), int(r.pos))
        key38 = fi37_map.get(key37) or lift.get(key37)
        if key38 is None:
            drop_reasons["no_lift"] += 1
            continue
        out_rec = dpad_hits.get(key38)
        if out_rec is None:
            drop_reasons["no_dpad"] += 1
            continue
        canonical = (out_rec["ref"], out_rec["alt"])
        exp_vals, ok = {}, True
        for e in exposures:
            src = fi_all.get(key38) if e == "FI" else luts[e].get(key37)
            al = align_pair(src, out_rec, canonical)
            if al is None:
                ok = False
                drop_reasons["exp_missing_or_allele"][e] += 1
                break
            exp_vals[e] = al["src"]
        if not ok:
            continue
        rec = dict(chr37=key37[0], pos37=key37[1], chr38=key38[0], pos38=key38[1],
                   primary=r.exposure, beta_out=out_rec["beta"], se_out=out_rec["se"],
                   pval_out=out_rec["pval"])
        rec.update({f"b_{e}": v["beta"] for e, v in exp_vals.items()})
        rec.update({f"se_{e}": v["se"] for e, v in exp_vals.items()})
        records.append(rec)
    dat = pd.DataFrame(records)
    print("MVMR drop reasons:", drop_reasons, flush=True)
    if len(dat) > len(exposures):
        Bx = dat[[f"b_{e}" for e in exposures]].values
        Sx = dat[[f"se_{e}" for e in exposures]].values
        fit = mv_ivw(Bx, dat["beta_out"].values, dat["se_out"].values, Sx)
        fit_exp = mv_ivw(Bx, dat["beta_out"].values, dat["se_out"].values, Sx, include_exp_var=True)
        cf = conditional_f(Bx, Sx)
        eg = mv_egger(Bx, dat["beta_out"].values, dat["se_out"].values)
        out["mvmr"] = dict(exposures=exposures, n_snps=len(dat),
                           ivw={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                for k, v in fit.items() if k != "cov"},
                           ivw_with_exp_var={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                             for k, v in fit_exp.items() if k != "cov"},
                           conditional_f=dict(zip(exposures, cf.tolist())),
                           mvmr_egger=({k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                       for k, v in eg.items()} if eg else None),
                           weak_instrument=bool(np.any(cf < 10)))
        dat.to_csv(os.path.join(RES, "mvmr_dataset.tsv"), sep="\t", index=False)
        print("MVMR n_snps", len(dat), "FI beta", fit["beta"][0], "se", fit["se"][0],
              "p", fit["pval"][0], "condF", cf, flush=True)

    # === 2. 两步中介 MR ===
    med = {}
    tot_h = pd.read_csv(os.path.join(RES, "DPAD_forward_harmonised.tsv"), sep="\t")
    for m in ["CRP", "GRIP", "WALK"]:
        lut, sig = panukb_signals(m)
        # a 路径：FI 工具（GRCh37）-> 中介
        fi_rows = []
        for r in fi37.itertuples():
            if pd.isna(r.pos37):
                continue
            rec = lut.get((str(r.chr37), int(r.pos37)))
            if rec is None:
                continue
            al = align_pair(dict(ref=r.ref, alt=r.alt, beta=r.beta, se=r.se, pval=r.pval, eaf=r.eaf),
                            rec, (str(r.ref).upper(), str(r.alt).upper()))
            if al is None:
                continue
            fi_rows.append(dict(rsid=r.rsid, beta_exp=r.beta, se_exp=r.se, pval_exp=r.pval,
                                beta_out=al["dst"]["beta"], se_out=al["dst"]["se"],
                                pval_out=al["dst"]["pval"]))
        a_dat = pd.DataFrame(fi_rows)
        a = mr_ivw(a_dat["beta_exp"], a_dat["beta_out"], a_dat["se_exp"], a_dat["se_out"]) if len(a_dat) >= 2 else None
        # b 路径：中介自身显著工具（GRCh37 -> GRCh38）-> DPAD
        b_rows = []
        for r in sig.itertuples():
            key38 = lift.get((str(r.chr), int(r.pos)))
            if key38 is None:
                continue
            out_rec = dpad_hits.get(key38)
            if out_rec is None:
                continue
            al = align_pair(dict(ref=r.ref, alt=r.alt, beta=r.beta, se=r.se, pval=r.pval, eaf=r.eaf),
                            out_rec, (str(r.ref).upper(), str(r.alt).upper()))
            if al is None:
                continue
            b_rows.append(dict(rsid=f"{r.chr}:{r.pos}", chr37=str(r.chr), pos37=int(r.pos),
                               chr38=key38[0], pos38=key38[1],
                               beta_exp=r.beta, se_exp=r.se, pval_exp=r.pval,
                               beta_out=al["dst"]["beta"], se_out=al["dst"]["se"],
                               pval_out=al["dst"]["pval"]))
        b_dat = pd.DataFrame(b_rows)
        b = mr_ivw(b_dat["beta_exp"], b_dat["beta_out"], b_dat["se_exp"], b_dat["se_out"]) if len(b_dat) >= 2 else None
        rng = np.random.default_rng(20261225)
        boots = []
        if a and b and len(a_dat) >= 2 and len(b_dat) >= 2 and len(tot_h) >= 2:
            be_a, se_a = a_dat["beta_exp"].values, a_dat["se_exp"].values
            bo_a, so_a = a_dat["beta_out"].values, a_dat["se_out"].values
            be_b, se_b = b_dat["beta_exp"].values, b_dat["se_exp"].values
            bo_b, so_b = b_dat["beta_out"].values, b_dat["se_out"].values
            be_t, se_t = tot_h["beta_exp"].values, tot_h["se_exp"].values
            bo_t, so_t = tot_h["beta_out"].values, tot_h["se_out"].values
            for _ in range(1000):
                aa = mr_ivw(be_a, rng.normal(bo_a, so_a), se_a, so_a)
                bb = mr_ivw(be_b, rng.normal(bo_b, so_b), se_b, so_b)
                tt = mr_ivw(be_t, rng.normal(bo_t, so_t), se_t, so_t)
                if aa and bb and tt and abs(tt["b"]) > 1e-8:
                    boots.append((aa["b"] * bb["b"], aa["b"] * bb["b"] / tt["b"]))
        delta = indirect_delta(a["b"], a["se"], b["b"], b["se"]) if (a and b) else None
        boot_arr = np.array(boots) if boots else None
        med[m] = dict(n_a=len(a_dat), n_b=len(b_dat), a=a, b=b,
                      b_f_range=([float((b_dat["beta_exp"] / b_dat["se_exp"]).pow(2).min()),
                                  float((b_dat["beta_exp"] / b_dat["se_exp"]).pow(2).max())] if len(b_dat) else None),
                      b_heterogeneity=(mr_ivw(b_dat["beta_exp"], b_dat["beta_out"],
                                              b_dat["se_exp"], b_dat["se_out"])["Q_pval"] if b else None),
                      indirect_delta=delta,
                      indirect_boot_ci=np.percentile(boot_arr[:, 0], [2.5, 97.5]).tolist() if boot_arr is not None else None,
                      proportion_boot=np.percentile(boot_arr[:, 1], [2.5, 50, 97.5]).tolist() if boot_arr is not None else None,
                      proportion_point=(delta["indirect"] / total_b) if (delta and abs(total_b) > 1e-8) else None)
        print(f"[{m}] nA={len(a_dat)} nB={len(b_dat)} a={a['b'] if a else None} b={b['b'] if b else None} "
              f"ind={delta['indirect'] if delta else None} prop={med[m]['proportion_point']}", flush=True)
        a_dat.to_csv(os.path.join(RES, f"mediation_{m}_a.tsv"), sep="\t", index=False)
        b_dat.to_csv(os.path.join(RES, f"mediation_{m}_b.tsv"), sep="\t", index=False)
    out["mediation"] = med

    # === 3. P<5e-6 阈值敏感性（GRCh38 FI 位点 -> GRCh38 DPAD） ===
    from run_mr_analysis import harmonise
    fi6 = load_fi(5e-6)
    keys38_6 = {(str(r.chr).replace("chr", ""), int(r.pos)) for r in fi6.itertuples()}
    dpad6 = extract_outcome_by_keys(OUT_FILES["DPAD"], keys38_6)
    d6, drop6 = harmonise(fi6, pd.DataFrame(list(dpad6.values())), "forward")
    out["threshold_5e6"] = dict(n_raw=len(fi6), n_harmonised=len(d6), dropped=drop6,
                                f_min=float(d6["F"].min()) if len(d6) else None,
                                ivw=mr_ivw(d6["beta_exp"], d6["beta_out"], d6["se_exp"], d6["se_out"]) if len(d6) >= 2 else None,
                                egger=mr_egger(d6["beta_exp"], d6["beta_out"], d6["se_exp"], d6["se_out"]) if len(d6) >= 3 else None,
                                weighted_median=mr_weighted_median(d6["beta_exp"], d6["beta_out"], d6["se_exp"], d6["se_out"]) if len(d6) >= 3 else None,
                                presso=mr_presso_approx(d6["beta_exp"], d6["beta_out"], d6["se_exp"], d6["se_out"]) if len(d6) >= 4 else None)
    print("P<5e-6 n", len(d6), "IVW", out["threshold_5e6"]["ivw"], flush=True)

    # === 4. 剔除与 BMI/T2D 强连锁的 FI 位点（统一 GRCh37 坐标比较） ===
    _, bmi_sig = panukb_signals("BMI")
    _, t2d_sig = panukb_signals("T2D")
    excl, detail = {}, {}
    for r in fi37.itertuples():
        if pd.isna(r.pos37):
            continue
        ch, p = str(r.chr37), int(r.pos37)
        for nm, sg in [("BMI", bmi_sig), ("T2D", t2d_sig)]:
            near = sg[(sg["chr"].astype(str) == ch) & ((sg["pos"] - p).abs() <= 1e6)]
            for s in near.itertuples():
                r2 = ensembl_r2_locus(ch, p, int(s.pos))
                if (np.isfinite(r2) and r2 >= R2_LD_MAX) or abs(int(s.pos) - p) <= 1000:
                    excl[r.rsid] = (r.chr, int(r.pos))
                    detail[r.rsid] = dict(trait=nm, locus=f"{ch}:{s.pos}", r2=float(r2) if np.isfinite(r2) else None)
                    break
            if r.rsid in excl:
                break
    d_clean = tot_h[~tot_h["rsid"].isin(excl)]
    out["exclude_metabolic_loci"] = dict(excluded=list(excl), detail=detail,
                                         n_remaining=len(d_clean),
                                         ivw=mr_ivw(d_clean["beta_exp"], d_clean["beta_out"],
                                                    d_clean["se_exp"], d_clean["se_out"]) if len(d_clean) >= 2 else None)
    print("excluded linked FI loci", list(excl), flush=True)

    json.dump(out, open(os.path.join(RES, "mvmr_mediation_results.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2, default=str)
    print("=== DONE: results/mvmr_mediation_results.json ===", flush=True)


if __name__ == "__main__":
    run_mvmr_analysis()
