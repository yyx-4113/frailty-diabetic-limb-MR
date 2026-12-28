## download_fi_chunked.py —— 分块断点续传下载 FI GWAS（规避 EBI FTP 长连接中断）
import os, time, gzip, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

OUT = os.path.dirname(os.path.abspath(__file__))
NAME = "FI_GCST90020053.h.tsv.gz"
URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
       "GCST90020001-GCST90021000/GCST90020053/harmonised/"
       "34431594-GCST90020053-EFO_0009885.h.tsv.gz")
CHUNK = 4 << 20  # 4 MB
PARTS = os.path.join(OUT, "fi_parts")
os.makedirs(PARTS, exist_ok=True)

r = requests.head(URL, timeout=60, allow_redirects=True)
r.raise_for_status()
TOTAL = int(r.headers["Content-Length"])
ranges = [(s, min(s + CHUNK - 1, TOTAL - 1)) for s in range(0, TOTAL, CHUNK)]
print(f"TOTAL={TOTAL} bytes, {len(ranges)} chunks", flush=True)


def fetch(idx, s, e):
    p = os.path.join(PARTS, f"part_{idx:04d}")
    exp = e - s + 1
    if os.path.exists(p) and os.path.getsize(p) == exp:
        return idx, True
    for attempt in range(8):
        try:
            with requests.get(URL, headers={"Range": f"bytes={s}-{e}"},
                              stream=True, timeout=60) as resp:
                if resp.status_code not in (200, 206):
                    raise RuntimeError(f"HTTP {resp.status_code}")
                buf = resp.content
                if len(buf) != exp:
                    raise RuntimeError(f"size {len(buf)} != {exp}")
                with open(p, "wb") as f:
                    f.write(buf)
                return idx, True
        except Exception as ex:
            if attempt == 7:
                print(f"[FAIL] chunk {idx}: {type(ex).__name__}: {ex}", flush=True)
                return idx, False
            time.sleep(1 + attempt * 0.5)


ok = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch, i, s, e) for i, (s, e) in enumerate(ranges)]
    for f in as_completed(futs):
        idx, good = f.result()
        ok += int(good)
        if ok % 10 == 0:
            print(f"chunks ok: {ok}/{len(ranges)}", flush=True)

if ok != len(ranges):
    raise SystemExit(f"INCOMPLETE: {ok}/{len(ranges)}")

target = os.path.join(OUT, NAME)
with open(target, "wb") as out:
    for i in range(len(ranges)):
        with open(os.path.join(PARTS, f"part_{i:04d}"), "rb") as f:
            out.write(f.read())
with gzip.open(target, "rb") as g:
    print("first line:", g.readline()[:300])
print("DONE", target, os.path.getsize(target), flush=True)
