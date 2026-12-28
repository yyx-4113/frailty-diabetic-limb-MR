## extract_dfu_panukb.py —— 从本地 Pan-UKBB DFU (categorical-20002-both_sexes-1468) 提取 FI 14 个工具位点
## 表型：diabetic neuropathy/ulcers，EUR 130 例 / 420,343 对照；基因组构建 GRCh37
import gzip
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
DFU_FILE = os.path.join(BASE, "PANUKBB_DFU_1468.tsv.bgz")

fi = pd.read_csv(os.path.join(RES, "fi_instruments_grch37.tsv"), sep="\t")
# rs9275160 经 UCSC hg19 dbSnp155Common 定位：chr6:32652620 (1-based), ref G, alt A
# rs10891490 经 UCSC hg19/hg38 dbSNP 锚点校准（chr11 偏移 -129278）定位：chr11:112885527, ref T, alt C
fi.loc[fi["rsid"] == "rs9275160", "chr37"] = 6
fi.loc[fi["rsid"] == "rs9275160", "pos37"] = 32652620
fi.loc[fi["rsid"] == "rs10891490", "chr37"] = 11
fi.loc[fi["rsid"] == "rs10891490", "pos37"] = 112885527
fi.to_csv(os.path.join(RES, "fi_instruments_grch37.tsv"), sep="\t", index=False)

targets = {}
for r in fi.itertuples():
    if pd.notna(r.pos37):
        targets[(str(int(r.chr37)), str(int(r.pos37)))] = r.rsid
print("targets:", len(targets), "/", len(fi), flush=True)

found = {}
with gzip.open(DFU_FILE, "rt", encoding="utf-8", errors="replace") as f:
    header = f.readline().rstrip("\n").split("\t")
    ix = {k: i for i, k in enumerate(header)}
    for line in f:
        if "\t" not in line:
            continue
        a = line.split("\t", maxsplit=len(header) + 1)
        key = (a[ix["chr"]], a[ix["pos"]])
        if key in targets:
            found[key] = a
            if len(found) == len(targets):
                break

rows = []
for r in fi.itertuples():
    key = (str(int(r.chr37)), str(int(r.pos37))) if pd.notna(r.pos37) else None
    a = found.get(key)
    if a is None:
        print("MISS", r.rsid, key, flush=True)
        continue
    def num(name):
        try:
            v = float(a[ix[name]])
            return v if np.isfinite(v) else np.nan
        except (ValueError, TypeError, IndexError):
            return np.nan
    neglogp = num("neglog10_pval_EUR")
    beta, se = num("beta_EUR"), num("se_EUR")
    af_ctrl = num("af_controls_EUR")
    rows.append(dict(
        rsid=r.rsid, chr=key[0], pos=key[1], ref=a[ix["ref"]], alt=a[ix["alt"]],
        fi_ref=r.ref, fi_alt=r.alt,
        beta=beta, se=se, neglog10p=neglogp,
        pval=10 ** (-neglogp) if np.isfinite(neglogp) else np.nan,
        eaf=af_ctrl, eaf_cases=num("af_cases_EUR"),
        low_confidence=a[ix["low_confidence_EUR"]],
        F=(beta / se) ** 2 if (se and se > 0 and np.isfinite(se)) else np.nan,
    ))

out = pd.DataFrame(rows)
p = os.path.join(RES, "panukb_DFU.tsv")
out.to_csv(p, sep="\t", index=False)
print("extracted", len(out), "/", len(fi), "->", p, flush=True)
print(out[["rsid", "chr", "pos", "ref", "alt", "fi_ref", "fi_alt", "beta", "se", "pval", "eaf", "low_confidence"]].to_string(index=False), flush=True)
