## extract_fi_grch37.py —— 将 FI 14 个 GRCh38 工具位点转换到 GRCh37 并补齐 Pan-UKBB 提取
import os, json, requests
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from bgzf_tabix import TabixHTTP
from extract_panukb import TRAITS, S3, CACHE, RES, get_tbi, rsids_to_grch37

fi = pd.read_csv(os.path.join(RES, "fi_instruments.tsv"), sep="\t")
rsids = fi["rsid"].astype(str).tolist()
m = rsids_to_grch37(rsids)
print("FI rsids mapped to GRCh37:", len(m), "/", len(rsids), flush=True)
fi["chr37"] = fi["rsid"].map(lambda x: m.get(x, (None, None))[0])
fi["pos37"] = fi["rsid"].map(lambda x: m.get(x, (None, None))[1])
print(fi[["rsid", "chr", "pos", "chr37", "pos37"]].to_string(index=False), flush=True)
fi.to_csv(os.path.join(RES, "fi_instruments_grch37.tsv"), sep="\t", index=False)


def extract_one(tag):
    cfg = TRAITS[tag]
    cache = get_tbi(tag, cfg["file"])
    tb = TabixHTTP(S3 + cfg["file"], timeout=90)
    tb.load_index(cache)
    header = tb.header().split("\t")
    ix = {k: header.index(k) for k in header}
    c = {"beta": "beta_EUR" if "beta_EUR" in ix else "beta_meta",
         "se": "se_EUR" if "se_EUR" in ix else "se_meta",
         "pval": "neglog10_pval_EUR" if "neglog10_pval_EUR" in ix else "neglog10_pval_meta",
         "eaf": "af_EUR" if "af_EUR" in ix else "af_meta"}
    by_chr = {}
    for r in fi.itertuples():
        if pd.notna(r.pos37):
            by_chr.setdefault(str(r.chr37), set()).add(int(r.pos37))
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
                try:
                    v = float(a[ix[name]])
                    return v if np.isfinite(v) else np.nan
                except (ValueError, TypeError, KeyError):
                    return np.nan
            neglogp = fld(c["pval"])
            beta, se = fld(c["beta"]), fld(c["se"])
            rows.append(dict(chr=ch, pos=pos, ref=a[ix["ref"]], alt=a[ix["alt"]],
                             beta=beta, se=se, neglog10p=neglogp,
                             pval=10 ** (-neglogp) if np.isfinite(neglogp) else np.nan,
                             eaf=fld(c["eaf"]), F=(beta / se) ** 2 if (se and se > 0) else np.nan))
    # 与已有结果合并去重
    p = os.path.join(RES, f"panukb_{tag}.tsv")
    old = pd.read_csv(p, sep="\t")
    old["chr"] = old["chr"].astype(str)
    new = pd.DataFrame(rows)
    if len(new):
        comb = pd.concat([old, new], ignore_index=True).drop_duplicates(subset=["chr", "pos"])
    else:
        comb = old
    comb.to_csv(p, sep="\t", index=False)
    print(f"[{tag}] FI GRCh37 added {len(new)}/{len(fi)}", flush=True)
    return tag, len(new)


with ThreadPoolExecutor(max_workers=3) as ex:
    for f in as_completed([ex.submit(extract_one, t) for t in TRAITS]):
        print(f.result(), flush=True)
