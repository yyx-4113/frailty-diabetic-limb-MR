## finish_dpn.py —— 并行分块补齐 DPN 文件尾部并校验 gzip
import os, time, gzip, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

OUT = os.path.dirname(os.path.abspath(__file__))
NAME = "FINNGEN_R9_DM_POLYNEURO.gz"
URL = "https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_DM_POLYNEURO.gz"
TARGET = os.path.join(OUT, NAME)
PARTS = os.path.join(OUT, "dpn_parts")
os.makedirs(PARTS, exist_ok=True)

r = requests.head(URL, timeout=60, allow_redirects=True)
r.raise_for_status()
TOTAL = int(r.headers["Content-Length"])
START = os.path.getsize(TARGET)
print(f"TOTAL={TOTAL}, current={START}, remaining={TOTAL-START}", flush=True)
CHUNK = 2 << 20
ranges = [(s, min(s + CHUNK - 1, TOTAL - 1)) for s in range(START, TOTAL, CHUNK)]
print(f"chunks={len(ranges)}", flush=True)


def fetch(i, s, e):
    p = os.path.join(PARTS, f"part_{i:04d}")
    exp = e - s + 1
    if os.path.exists(p) and os.path.getsize(p) == exp:
        return i, True
    for attempt in range(8):
        try:
            resp = requests.get(URL, headers={"Range": f"bytes={s}-{e}"}, timeout=60)
            if resp.status_code not in (200, 206) or len(resp.content) != exp:
                raise RuntimeError(f"HTTP {resp.status_code} size {len(resp.content)} != {exp}")
            with open(p, "wb") as f:
                f.write(resp.content)
            return i, True
        except Exception as ex:
            if attempt == 7:
                print(f"[FAIL] chunk {i}: {ex}", flush=True)
                return i, False
            time.sleep(1 + attempt * 0.5)


ok = 0
with ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(fetch, i, s, e) for i, (s, e) in enumerate(ranges)]
    for f in as_completed(futs):
        ok += int(f.result()[1])
        if ok % 5 == 0:
            print(f"chunks ok: {ok}/{len(ranges)}", flush=True)
if ok != len(ranges):
    raise SystemExit(f"INCOMPLETE {ok}/{len(ranges)}")
with open(TARGET, "ab") as out:
    for i in range(len(ranges)):
        with open(os.path.join(PARTS, f"part_{i:04d}"), "rb") as f:
            out.write(f.read())
print("assembled", os.path.getsize(TARGET), flush=True)
with gzip.open(TARGET, "rb") as g:
    print("header:", g.readline()[:250])
print("GZIP OK", flush=True)
