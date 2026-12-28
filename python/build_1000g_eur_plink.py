## build_1000g_eur_plink.py —— 构建本地 1000G Phase 3 EUR plink bfile（仅目标位点）
## 目的：以官方 1000G Phase 3 (GRCh37) 基因型构建局部 plink 参考面板，
##       对 FI P<5e-8 全部位点执行严格 LD 剪枝（10 Mb, r2<0.001），复核 14 个工具。
import os, gzip, json, time, requests
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from bgzf_tabix import TabixHTTP

HERE = os.path.dirname(os.path.abspath(__file__))
LD = os.path.join(HERE, "ld1000g")
RES = os.path.join(HERE, "results")
S3 = "https://1000genomes.s3.amazonaws.com/release/20130502/"
VCF_TMPL = S3 + "ALL.chr{ch}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
os.makedirs(LD, exist_ok=True)


def fi_p5e8():
    """读取 FI harmonised GWAS 中 P<5e-8 的全部位点（GRCh38）。"""
    p = os.path.join(HERE, "FI_GCST90020053.h.tsv.gz")
    use = ["hm_rsid", "hm_chrom", "hm_pos", "hm_other_allele", "hm_effect_allele",
           "hm_beta", "standard_error", "p_value", "hm_effect_allele_frequency"]
    d = pd.read_csv(p, sep="\t", usecols=use, compression="gzip", low_memory=False)
    d = d[(d["p_value"] < 5e-8) & d["hm_pos"].notna() & d["hm_chrom"].notna()].copy()
    d["hm_chrom"] = d["hm_chrom"].astype(str)
    d["hm_chrom"] = d["hm_chrom"].str.replace("chr", "", regex=False)
    d = d[d["hm_chrom"].isin([str(i) for i in range(1, 23)])].copy()
    d["hm_pos"] = d["hm_pos"].astype(int)
    d["rsid"] = d["hm_rsid"].astype(str)
    return d.reset_index(drop=True)


def rsid_to_grch37_bulk(rsids):
    """Ensembl GRCh37 REST 批量映射；多重映射时取主染色体 1-22 的唯一记录。"""
    cache = os.path.join(LD, "rsid_grch37.json")
    out = json.load(open(cache, encoding="utf-8")) if os.path.exists(cache) else {}
    todo = [r for r in rsids if r not in out]
    print(f"[lift37] total={len(rsids)} cached={len(rsids)-len(todo)} todo={len(todo)}", flush=True)
    for i in range(0, len(todo), 50):
        chunk = todo[i:i + 50]
        for attempt in range(4):
            try:
                r = requests.post("https://grch37.rest.ensembl.org/variation/human",
                                  headers={"Content-Type": "application/json"},
                                  json={"ids": chunk}, timeout=90)
                r.raise_for_status()
                j = r.json()
                for rs, rec in j.items():
                    maps = [m for m in rec.get("mappings", [])
                            if m.get("assembly_name") == "GRCh37"
                            and str(m.get("seq_region_name", "")).isdigit()
                            and 1 <= int(m["seq_region_name"]) <= 22]
                    # 主染色体映射按坐标去重；若多个候选取第一个（主组装）
                    uniq = {(str(m["seq_region_name"]), int(m["start"]), m.get("allele_string", ""))
                            for m in maps}
                    if len(uniq) == 1:
                        ch, pos, _ = next(iter(uniq))
                        out[rs] = [ch, pos]
                    elif len(uniq) > 1:
                        # 多重主染色体映射：记录为 None，后续按单条 GET 精确处理
                        out[rs] = None
                    else:
                        out[rs] = None
                break
            except Exception as e:
                if attempt == 3:
                    print(f"[lift37] batch failed {chunk[:3]}: {e}", flush=True)
                time.sleep(1 + attempt)
        if (i // 50) % 10 == 0:
            print(f"  batch {i}/{len(todo)}", flush=True)
    # 多重映射位点：单条 GET 取主染色体首条
    multi = [r for r in rsids if r in out and out[r] is None]
    for rs in multi:
        try:
            r = requests.get(f"https://grch37.rest.ensembl.org/variation/human/{rs}?content-type=application/json",
                             timeout=30)
            rec = r.json()
            maps = [m for m in rec.get("mappings", [])
                    if m.get("assembly_name") == "GRCh37"
                    and str(m.get("seq_region_name", "")).isdigit()
                    and 1 <= int(m["seq_region_name"]) <= 22]
            if maps:
                m = maps[0]
                out[rs] = [str(m["seq_region_name"]), int(m["start"])]
        except Exception:
            pass
    json.dump(out, open(cache, "w", encoding="utf-8"))
    return out


def get_eur_samples():
    panel = os.path.join(LD, "samples_panel.txt")
    if not os.path.exists(panel):
        r = requests.get(S3 + "integrated_call_samples_v3.20130502.ALL.panel", timeout=60)
        r.raise_for_status()
        open(panel, "wb").write(r.content)
    p = pd.read_csv(panel, sep="\t")
    return set(p[p.super_pop == "EUR"]["sample"].tolist())


def get_tbi(ch):
    dst = os.path.join(LD, f"chr{ch}.tbi")
    if not os.path.exists(dst) or os.path.getsize(dst) < 10000:
        r = requests.get(VCF_TMPL.format(ch=ch) + ".tbi", timeout=120)
        r.raise_for_status()
        open(dst, "wb").write(r.content)
    return dst


def extract_chrom(args):
    ch, positions, eur = args
    tbi = get_tbi(ch)
    tb = TabixHTTP(VCF_TMPL.format(ch=ch), timeout=120)
    t0 = time.time()
    found = tb.fetch_positions_bins(str(ch), positions, tbi, max_workers=8)
    hdr = tb.header()
    hlines = [l for l in hdr.splitlines() if l.startswith("#CHROM")]
    cols = hlines[0].split("\t")
    eur_idx = [i for i, c in enumerate(cols) if c in eur]
    keep = list(range(9)) + eur_idx
    out_lines = []
    for p in sorted(positions):
        ln = found.get(p)
        if ln is None:
            continue
        a = ln.split("\t")
        if len(a) != len(cols):
            continue
        # 仅保留双等位 SNP，避免 plink2 处理多等位 / 长 SV
        if len(a[4].split(",")) != 1 or len(a[3]) != 1 or a[4] in ("<DEL>", "<DUP>", "<INS>", "."):
            continue
        out_lines.append("\t".join(a[i] for i in keep))
    print(f"[chr{ch}] requested={len(positions)} found_vcf={len(found)} kept_snp={len(out_lines)} "
          f"eur_samples={len(eur_idx)} sec={round(time.time()-t0,1)}", flush=True)
    return ch, hlines, out_lines


def main():
    fi = fi_p5e8()
    print("FI P<5e-8 loci:", len(fi), flush=True)
    m = rsid_to_grch37_bulk(fi["rsid"].tolist())
    fi["chr37"] = fi["rsid"].map(lambda x: m.get(x, [None, None])[0] if m.get(x) else None)
    fi["pos37"] = fi["rsid"].map(lambda x: m.get(x, [None, None])[1] if m.get(x) else None)
    fi.to_csv(os.path.join(LD, "fi_p5e8_grch37.tsv"), sep="\t", index=False)
    mapped = fi[fi["chr37"].notna()]
    print("mapped to GRCh37:", len(mapped), "/", len(fi), flush=True)

    # 附加：反向工具与 MVMR 联合工具（用于 r2 核验）
    extra = []
    for fn in ["DPAD_reverse_instruments.tsv", "DPN_reverse_instruments.tsv"]:
        d = pd.read_csv(os.path.join(RES, fn), sep="\t")
        for r in d.itertuples():
            extra.append((str(r.chr), int(r.pos), r.rsid))
    mvmr = pd.read_csv(os.path.join(RES, "mvmr_dataset.tsv"), sep="\t")
    for r in mvmr.itertuples():
        extra.append((str(r.chr37), int(r.pos37), ""))

    by_chr = {}
    for r in mapped.itertuples():
        by_chr.setdefault(str(r.chr37), set()).add(int(r.pos37))
    for ch, pos, rs in extra:
        by_chr.setdefault(str(ch), set()).add(int(pos))

    eur = get_eur_samples()
    print("EUR samples:", len(eur), "chromosomes:", len(by_chr), flush=True)

    tasks = [(ch, sorted(ps), eur) for ch, ps in by_chr.items()]
    results = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(extract_chrom, t) for t in tasks]
        for f in as_completed(futs):
            results.append(f.result())

    hlines = next((h for _, h, lines in results if h and lines), None)
    vcf = os.path.join(LD, "1000g_eur_targets.vcf")
    with open(vcf, "w", encoding="utf-8") as out:
        for l in hlines:
            out.write(l + "\n")
        for _, _, lines in sorted(results, key=lambda x: int(x[0])):
            for l in lines:
                out.write(l + "\n")
    print("wrote VCF:", vcf, "size", os.path.getsize(vcf), flush=True)

    # 生成 plink2 clump 报告（FI P<5e-8 全部 GRCh37 位点）
    clump = mapped[["chr37", "pos37", "rsid", "p_value", "hm_effect_allele", "hm_beta", "standard_error"]].copy()
    clump.columns = ["CHROM", "POS", "ID", "P", "A1", "BETA", "SE"]
    clump["CHROM"] = clump["CHROM"].astype(str)
    clump["POS"] = clump["POS"].astype(int)
    clump.to_csv(os.path.join(LD, "fi_p5e8.clump"), sep="\t", index=False)
    print("wrote clump report:", len(clump), flush=True)


if __name__ == "__main__":
    main()
