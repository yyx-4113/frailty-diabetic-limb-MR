## extract_panukb.py —— 从 Pan-UKBB 官方 tabix 文件提取 EUR 分层效应
## 目标：FI 14 位点 + 各协变量/中介 GWAS Catalog 已核验顶层位点（P<5e-8 候选）
import os, re, json, time, requests
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from bgzf_tabix import TabixHTTP

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
CACHE = os.path.join(RES, "tbi_cache")
os.makedirs(CACHE, exist_ok=True)
S3 = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"

# Pan-UKBB 表型（EUR 样本量来自官方 phenotype_manifest.tsv.bgz）
TRAITS = {
    "BMI": dict(file="continuous-21001-both_sexes-irnt.tsv.bgz",
                gcst="GCST90018947", n=419163, ncase=None, ncontrol=None,
                desc="BMI (inverse-rank normal transformed, EUR)"),
    "T2D": dict(file="phecode-250.2-both_sexes.tsv.bgz",
                gcst="GCST006867", n=418949, ncase=22768, ncontrol=396181,
                desc="Type 2 diabetes phecode 250.2 (EUR)"),
    "EDU": dict(file="continuous-845-both_sexes.tsv.bgz",
                gcst="GCST006442", n=283575, ncase=None, ncontrol=None,
                desc="Age completed full-time education (EUR)"),
    "CRP": dict(file="biomarkers-30710-both_sexes-irnt.tsv.bgz",
                gcst="GCST90029070", n=400094, ncase=None, ncontrol=None,
                desc="C-reactive protein (IRNT, EUR)"),
    "GRIP": dict(file="continuous-46-both_sexes-irnt.tsv.bgz",
                 gcst="GCST005235", n=418776, ncase=None, ncontrol=None,
                 desc="Left hand grip strength (IRNT, EUR)"),
    "WALK": dict(file="continuous-924-both_sexes.tsv.bgz",
                 gcst="GCST011122", n=417933, ncase=None, ncontrol=None,
                 desc="Usual walking pace (EUR)"),
}


def fetch_gcst_loci(gcst):
    """从 GWAS Catalog v2 获取该研究的显著位点 rsid + 近似 P 值。
    注意：API v2 的 locations 为 GRCh38，需经 Ensembl GRCh37 转换后匹配 Pan-UKBB。"""
    loci, page = [], 0
    while True:
        r = requests.get(f"https://www.ebi.ac.uk/gwas/api/v2/studies/{gcst}/associations",
                         params={"page": page, "pageSize": 500}, timeout=40)
        r.raise_for_status()
        j = r.json()
        assocs = j.get("_embedded", {}).get("associations", [])
        if not assocs:
            break
        for a in assocs:
            rs = (a.get("riskAllele") or [{}])[0].get("key", "")
            if not rs.startswith("rs"):
                continue
            try:
                p_approx = float(a.get("pValue", 1)) * (10 ** int(a.get("pValueExponent", 0)))
            except (TypeError, ValueError):
                p_approx = 1.0
            loci.append((rs, p_approx))
        pg = j.get("page", {})
        page += 1
        if page >= pg.get("totalPages", 1):
            break
    # 去重取最小 P
    best = {}
    for rs, pv in loci:
        if rs not in best or pv < best[rs]:
            best[rs] = pv
    return sorted(best.items(), key=lambda x: x[1])


def rsids_to_grch37(rsids):
    """Ensembl GRCh37 archive REST 批量查询 rsid -> (chr, pos)。"""
    out = {}
    for i in range(0, len(rsids), 50):
        chunk = rsids[i:i + 50]
        for attempt in range(4):
            try:
                r = requests.post("https://grch37.rest.ensembl.org/variation/human",
                                  headers={"Content-Type": "application/json"},
                                  json={"ids": chunk}, timeout=60)
                r.raise_for_status()
                j = r.json()
                for rs, rec in j.items():
                    maps = [m for m in rec.get("mappings", [])
                            if m.get("assembly_name") == "GRCh37" and m.get("seq_region_name")]
                    if len(maps) == 1:
                        out[rs] = (str(maps[0]["seq_region_name"]), int(maps[0]["start"]))
                break
            except Exception:
                if attempt == 3:
                    print(f"[GRCh37] batch failed: {chunk[:3]}", flush=True)
                time.sleep(1 + attempt)
    return out


def get_tbi(tag, fname):
    cache = os.path.join(CACHE, f"{tag}.tbi")
    if os.path.exists(cache) and os.path.getsize(cache) > 1000:
        return cache
    url = S3 + fname + ".tbi"
    for attempt in range(6):
        try:
            r = requests.get(url, timeout=180)
            r.raise_for_status()
            open(cache, "wb").write(r.content)
            return cache
        except Exception as e:
            if attempt == 5:
                raise
            time.sleep(2 + attempt * 2)


def windows_for_positions(positions, win=200000):
    """把目标位置按染色体合并为 <=200kb 的提取窗口。"""
    by_chr = {}
    for p in positions:
        by_chr.setdefault(p[0], set()).add(p[1])
    out = []
    for ch, ps in by_chr.items():
        ps = sorted(ps)
        cur = [ps[0], ps[0]]
        for x in ps[1:]:
            if x - cur[1] <= win:
                cur[1] = x
            else:
                out.append((ch, cur[0], cur[1]))
                cur = [x, x]
        out.append((ch, cur[0], cur[1]))
    return out


def extract_trait(tag, cfg, target_positions):
    cache = get_tbi(tag, cfg["file"])
    tb = TabixHTTP(S3 + cfg["file"], timeout=90)
    tb.load_index(cache)
    hdr_line = tb.header()
    header = hdr_line.split("\t")
    ix = {k: header.index(k) for k in header}
    c = {
        "beta": "beta_EUR" if "beta_EUR" in ix else "beta_meta",
        "se": "se_EUR" if "se_EUR" in ix else "se_meta",
        "pval": "neglog10_pval_EUR" if "neglog10_pval_EUR" in ix else "neglog10_pval_meta",
        "eaf": "af_EUR" if "af_EUR" in ix else ("af_meta" if "af_meta" in ix else None),
    }
    print(f"[{tag}] schema beta={c['beta']} se={c['se']} p={c['pval']}", flush=True)
    by_chr = {}
    for ch, pos in target_positions:
        by_chr.setdefault(str(ch).replace("chr", ""), set()).add(int(pos))
    rows = []
    for ch, ps in by_chr.items():
        found = tb.fetch_positions(ch, ps, cache)
        for pos in sorted(ps):
            ln = found.get(pos)
            if ln is None:
                continue
            a = ln.split("\t")
            if len(a) < len(header):
                continue
            def fld(name):
                if name is None or name not in ix:
                    return np.nan
                try:
                    v = float(a[ix[name]])
                    return v if np.isfinite(v) else np.nan
                except (ValueError, TypeError):
                    return np.nan
            neglogp = fld(c["pval"])
            p = 10 ** (-neglogp) if np.isfinite(neglogp) else np.nan
            beta, se = fld(c["beta"]), fld(c["se"])
            rows.append(dict(chr=ch, pos=pos, ref=a[ix["ref"]], alt=a[ix["alt"]],
                             beta=beta, se=se, neglog10p=neglogp, pval=p,
                             eaf=fld(c["eaf"]), F=(beta / se) ** 2 if (se and se > 0) else np.nan))
        print(f"[{tag}] chr{ch}: {len(found)}/{len(ps)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, f"panukb_{tag}.tsv"), sep="\t", index=False)
    print(f"[{tag}] matched {len(df)}/{len(set(target_positions))} positions", flush=True)
    return df


def main():
    fi = pd.read_csv(os.path.join(RES, "fi_instruments.tsv"), sep="\t")
    fi_pos = [(str(r.chr).replace("chr", ""), int(r.pos)) for r in fi.itertuples()]
    fi_set = set(fi_pos)
    print("FI instruments:", len(fi_set), flush=True)

    # 并行获取 GWAS Catalog 顶层位点与 tbi 索引
    def prep(tag):
        loci = fetch_gcst_loci(TRAITS[tag]["gcst"])
        tbi = get_tbi(tag, TRAITS[tag]["file"])
        return tag, loci, tbi
    cat_loci = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(prep, t) for t in TRAITS]
        for f in as_completed(futs):
            tag, loci, _ = f.result()
            cat_loci[tag] = loci
            print(f"[{tag}] GWAS Catalog {TRAITS[tag]['gcst']} rsids={len(loci)}", flush=True)

    # 所有候选 rsid 批量转 GRCh37
    all_rs = sorted({rs for loci in cat_loci.values() for rs, _ in loci[:60]})
    print("converting rsids to GRCh37:", len(all_rs), flush=True)
    grch37 = rsids_to_grch37(all_rs)
    print("GRCh37 mapped:", len(grch37), flush=True)

    all_pos = set(fi_pos)
    for tag, loci in cat_loci.items():
        # 按 P 值排序、10 Mb 距离聚类（GRCh37 坐标），每个表型保留最多 25 个独立顶层位点
        cand = []
        for rs, pv in loci[:60]:
            if rs in grch37:
                cand.append((grch37[rs][0], grch37[rs][1], rs, pv))
        kept, seen, kept_rs = [], [], []
        for ch, pos, rs, pv in cand:
            if not any((c[0] == ch and abs(c[1] - pos) <= 10000000) for c in seen):
                seen.append((ch, pos))
                kept.append((ch, pos))
                kept_rs.append((rs, pv, ch, pos))
                if len(kept) >= 25:
                    break
        all_pos |= set(kept)
        print(f"[{tag}] 25 independent GRCh37 top loci (first: {kept_rs[:2]})", flush=True)
    print("union target positions:", len(all_pos), flush=True)

    # 并行提取各 trait
    results = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(extract_trait, tag, cfg, all_pos): tag for tag, cfg in TRAITS.items()}
        for f in as_completed(futs):
            tag = futs[f]
            try:
                results[tag] = f.result()
            except Exception as e:
                print(f"[{tag}] EXTRACT ERROR: {type(e).__name__}: {e}", flush=True)

    meta = {t: dict(**cfg, n_loci=len(cat_loci.get(t, [])),
                    n_matched=len(results.get(t, []))) for t, cfg in TRAITS.items()}
    json.dump({"traits": meta, "fi_positions": [list(x) for x in fi_pos]},
              open(os.path.join(RES, "panukb_meta.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print("=== DONE ===", flush=True)


if __name__ == "__main__":
    main()
