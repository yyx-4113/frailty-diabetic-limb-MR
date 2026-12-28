## download_covariates.py —— 分块断点续传下载 MVMR/中介所需 GWAS（EBI FTP）
import os, time, gzip, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

OUT = os.path.dirname(os.path.abspath(__file__))
BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
CHUNK = 2 << 20  # 2 MB

TARGETS = [
    ("BMI", "GCST90029007", "GCST90029001-GCST90030000",
     "29892013-GCST90029007-EFO_0004340.h.tsv.gz"),
    ("T2D", "GCST90038634", "GCST90038001-GCST90039000",
     "33959723-GCST90038634-EFO_0001360.h.tsv.gz"),
    ("EDU", "GCST90029013", "GCST90029001-GCST90030000",
     "29892013-GCST90029013-EFO_0011015.h.tsv.gz"),
    ("CRP", "GCST90029070", "GCST90029001-GCST90030000",
     "35459240-GCST90029070-EFO_0004458.h.tsv.gz"),
    ("GRIP", "GCST90014019", "GCST90014001-GCST90015000",
     "GCST90014019.h.tsv.gz"),
]


def head_with_retry(url):
    for a in range(12):
        try:
            r = requests.head(url, timeout=40, allow_redirects=True)
            r.raise_for_status()
            return int(r.headers["Content-Length"])
        except Exception as e:
            if a == 11:
                raise
            time.sleep(1 + a * 0.5)


def fetch(url, part_path, s, e):
    exp = e - s + 1
    if os.path.exists(part_path) and os.path.getsize(part_path) == exp:
        return True
    for attempt in range(12):
        try:
            resp = requests.get(url, headers={"Range": f"bytes={s}-{e}"},
                                stream=True, timeout=60)
            if resp.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {resp.status_code}")
            buf = resp.content
            if len(buf) != exp:
                raise RuntimeError(f"size {len(buf)} != {exp}")
            tmp = part_path + ".tmp"
            with open(tmp, "wb") as f:
                f.write(buf)
            os.replace(tmp, part_path)
            return True
        except Exception as ex:
            if attempt == 11:
                print(f"  [FAIL] {os.path.basename(part_path)}: {type(ex).__name__}: {str(ex)[:100]}", flush=True)
                return False
            time.sleep(min(8, 0.8 + attempt * 0.6))


def download_one(tag, gid, bucket, fname):
    url = f"{BASE}{bucket}/{gid}/harmonised/{fname}"
    target = os.path.join(OUT, f"{tag}_{gid}.h.tsv.gz")
    parts = os.path.join(OUT, f"parts_{tag}")
    os.makedirs(parts, exist_ok=True)
    total = head_with_retry(url)
    ranges = [(s, min(s + CHUNK - 1, total - 1)) for s in range(0, total, CHUNK)]
    print(f"[{tag}] {gid} total={total/1e6:.1f}MB chunks={len(ranges)}", flush=True)
    ok = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(fetch, url, os.path.join(parts, f"p_{i:04d}"), s, e)
                for i, (s, e) in enumerate(ranges)]
        for f in as_completed(futs):
            ok += int(f.result())
            if ok % 40 == 0:
                print(f"[{tag}] {ok}/{len(ranges)}", flush=True)
    if ok != len(ranges):
        print(f"[{tag}] INCOMPLETE {ok}/{len(ranges)} — rerun to resume", flush=True)
        return False
    with open(target, "wb") as out:
        for i in range(len(ranges)):
            with open(os.path.join(parts, f"p_{i:04d}"), "rb") as f:
                out.write(f.read())
    with gzip.open(target, "rb") as g:
        hdr = g.readline()[:200]
    print(f"[{tag}] DONE {os.path.basename(target)} size={os.path.getsize(target)} hdr={hdr[:120]}", flush=True)
    return True


if __name__ == "__main__":
    tag_filter = set(__import__("sys").argv[1:])
    for tag, gid, bucket, fname in TARGETS:
        if tag_filter and tag not in tag_filter:
            continue
        try:
            download_one(tag, gid, bucket, fname)
        except Exception as e:
            print(f"[{tag}] ERROR {type(e).__name__}: {e}", flush=True)
