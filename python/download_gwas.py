## download_gwas.py —— 下载手稿 B 所需的公开 GWAS 汇总统计（无认证源）
## 全部为官方公开文件，支持断点续传与 gzip 完整性校验
import os, sys, time, gzip, hashlib, requests
from concurrent.futures import ThreadPoolExecutor, as_completed

OUT = os.path.dirname(os.path.abspath(__file__))

FILES = {
    "FI_GCST90020053.h.tsv.gz":
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90020001-GCST90021000/GCST90020053/harmonised/34431594-GCST90020053-EFO_0009885.h.tsv.gz",
    "FINNGEN_R7_DM_PERIPHATHERO.gz":
        "https://storage.googleapis.com/finngen-public-data-r7/summary_stats/finngen_R7_DM_PERIPHATHERO.gz",
    "FINNGEN_R9_DM_POLYNEURO.gz":
        "https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_DM_POLYNEURO.gz",
}


def download(name, url, retries=5):
    path = os.path.join(OUT, name)
    for attempt in range(retries):
        existing = os.path.getsize(path) if os.path.exists(path) else 0
        head = requests.head(url, timeout=60, allow_redirects=True)
        head.raise_for_status()
        total = int(head.headers.get("Content-Length", 0))
        if existing == total and total > 0:
            print(f"[SKIP] {name}: complete ({total} bytes)", flush=True)
            break
        headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
        try:
            with requests.get(url, headers=headers, stream=True, timeout=120) as r:
                if r.status_code == 416:  # 已完整
                    break
                r.raise_for_status()
                mode = "ab" if existing > 0 and r.status_code == 206 else "wb"
                got = existing if mode == "ab" else 0
                t0 = time.time()
                with open(path, mode) as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        if chunk:
                            f.write(chunk)
                            got += len(chunk)
                            if got % (50 << 20) < (1 << 20):
                                print(f"[DL] {name}: {got/1e6:.0f}/{total/1e6:.0f} MB "
                                      f"({(got-existing)/1e6/(time.time()-t0):.2f} MB/s)", flush=True)
                print(f"[DONE] {name}: {os.path.getsize(path)} bytes", flush=True)
        except Exception as e:
            print(f"[RETRY {attempt+1}] {name}: {type(e).__name__}: {e}", flush=True)
            time.sleep(2)
            continue
        # 校验 gzip 完整性
        try:
            with gzip.open(path, "rb") as g:
                g.read(1024)
            print(f"[GZIP OK] {name}", flush=True)
            return name, os.path.getsize(path)
        except Exception as e:
            print(f"[GZIP BAD] {name}: {e}; removing", flush=True)
            os.remove(path)
    return name, -1


if __name__ == "__main__":
    targets = sys.argv[1:] if len(sys.argv) > 1 else list(FILES.keys())
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(download, k, FILES[k]): k for k in targets}
        for f in as_completed(futs):
            print("RESULT", f.result(), flush=True)
