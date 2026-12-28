## bgzf_tabix.py —— 纯 Python 的 HTTP 远程 tabix/BGZF 区域提取（无需 pysam）
import struct, zlib, gzip, requests, io, time

CHUNK_SIZE = 1 << 16


def reg2bins(beg, end):
    """0-based half-open -> 标准 tabix bin 列表（5 级：1,9,73,585,4681）。"""
    if beg >= end:
        return []
    end -= 1
    res = [1]
    for off, shift in ((1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)):
        res.extend(range(off + (beg >> shift), off + (end >> shift) + 1))
    return res


class TabixHTTP:
    def __init__(self, url, tbi_url=None, timeout=60):
        self.url = url
        self.tbi_url = tbi_url or (url + ".tbi")
        self.timeout = timeout
        self._size = None
        self._index = None
        self._block_cache = {}

    def size(self):
        if self._size is None:
            r = requests.head(self.url, timeout=self.timeout, allow_redirects=True)
            r.raise_for_status()
            self._size = int(r.headers["Content-Length"])
        return self._size

    def get_range(self, start, end):
        """获取压缩文件字节区间 [start, end]（含端点）。"""
        end = min(end, self.size() - 1)
        if start > end:
            return b""
        for attempt in range(6):
            try:
                with requests.get(self.url, headers={"Range": f"bytes={start}-{end}"},
                                  stream=True, timeout=40) as r:
                    if r.status_code != 206:
                        r.close()
                        raise IOError(f"HTTP {r.status_code}")
                    buf = b""
                    for chunk in r.iter_content(65536):
                        buf += chunk
                        if len(buf) >= end - start + 1:
                            break
                    if len(buf) == end - start + 1:
                        return buf
            except Exception:
                pass
            time.sleep(0.5 + attempt * 0.5)
        raise IOError(f"range failed: {start}-{end}")

    def load_index(self, cache_path=None):
        if self._index is not None:
            return self._index
        import os
        if cache_path and os.path.exists(cache_path):
            buf = gzip.decompress(open(cache_path, "rb").read())
        else:
            r = requests.get(self.tbi_url, timeout=self.timeout)
            r.raise_for_status()
            if cache_path:
                os.makedirs(os.path.dirname(cache_path), exist_ok=True)
                open(cache_path, "wb").write(r.content)
            buf = gzip.decompress(r.content)
        pos = 0
        magic = buf[pos:pos + 4]; pos += 4
        assert magic == b"TBI\x01", f"bad tbi magic {magic}"
        vals = struct.unpack_from("<8i", buf, pos); pos += 32
        n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = vals
        names = buf[pos:pos + l_nm].decode("ascii").rstrip("\x00").split("\x00")
        pos += l_nm
        refs = {}
        for name in names:
            n_bin, = struct.unpack_from("<i", buf, pos); pos += 4
            bins = {}
            for _ in range(n_bin):
                b, n_chunk = struct.unpack_from("<II", buf, pos); pos += 8
                chunks = []
                for _ in range(n_chunk):
                    beg, end = struct.unpack_from("<QQ", buf, pos); pos += 16
                    chunks.append((beg >> 16, beg & 0xffff, end >> 16, end & 0xffff))
                bins[b] = chunks
            n_intv, = struct.unpack_from("<i", buf, pos); pos += 4
            ioff = struct.unpack_from(f"<{n_intv}Q", buf, pos)
            pos += 8 * n_intv
            refs[name] = dict(bins=bins, ioff=ioff)
        self._index = dict(format=fmt, col_seq=col_seq, col_beg=col_beg,
                           col_end=col_end, names=names, refs=refs)
        return self._index

    def _block(self, coffset):
        """返回该 BGZF 压缩块的 (coffset, bsize, 解压内容)。"""
        if coffset in self._block_cache:
            return self._block_cache[coffset]
        hdr = self.get_range(coffset, coffset + 63)
        if len(hdr) < 18 or hdr[:3] != b"\x1f\x8b\x08":
            raise IOError(f"bad BGZF header at {coffset}")
        xlen = struct.unpack_from("<H", hdr, 10)[0]
        extra = hdr[12:12 + xlen]
        bsize = None
        p = 0
        while p + 4 <= len(extra):
            si1, si2, slen = struct.unpack_from("<BBH", extra, p)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", extra, p + 4)[0] + 1
                break
            p += 4 + slen
        if bsize is None:
            raise IOError(f"no BC field at {coffset}")
        raw = hdr[:bsize] if bsize <= len(hdr) else hdr + self.get_range(coffset + len(hdr), coffset + bsize - 1)
        dec = zlib.decompress(raw, 16 + 15)
        out = (coffset, bsize, dec)
        self._block_cache[coffset] = out
        return out

    def fetch(self, chrom, beg, end, cache_path=None):
        """基于 tabix 线性索引（ioff）定位并从该压缩偏移起顺序解压 BGZF 块，
        返回区域 [beg, end) 内所有行（0-based）。避免 bin 方案歧义。"""
        idx = self.load_index(cache_path)
        if chrom not in idx["refs"]:
            return []
        ref = idx["refs"][chrom]
        ioff = ref["ioff"]
        i = max(0, min((beg // 16384), len(ioff) - 1))
        off = ioff[i] >> 16
        if off <= 0:
            off = 0
        col_seq, col_beg = idx["col_seq"], idx["col_beg"]
        out, seen = [], set()
        max_bytes = 32 << 20
        fetched = 0
        while fetched < max_bytes:
            span = 262144
            raw = self.get_range(off, min(off + span - 1, self.size() - 1))
            p = 0
            reached = False
            while p + 18 <= len(raw):
                try:
                    coffset, bsize, dec = self._block(off + p)
                except Exception:
                    break
                for line in dec.splitlines():
                    if not line or line.startswith(b"#") or line.startswith(b"chr\tpos\t"):
                        continue
                    parts = line.split(b"\t")
                    if len(parts) < max(col_seq, col_beg):
                        continue
                    if parts[col_seq - 1] != chrom.encode("ascii"):
                        continue
                    try:
                        pos0 = int(parts[col_beg - 1]) - 1
                    except ValueError:
                        continue
                    if pos0 >= end:
                        reached = True
                        break
                    if pos0 >= beg and tuple(parts) not in seen:
                        seen.add(tuple(parts))
                        out.append(line.decode("utf-8", errors="replace"))
                if reached:
                    break
                p += bsize
            fetched += p
            if reached or p < len(raw) - 18 or off + p >= self.size():
                break
            off += p
        return out

    def _blocks_from_bytes(self, buf, base_offset):
        """从一次范围请求得到的连续 BGZF 字节流中解析所有块，返回 (offset, 解压文本)。"""
        out = []
        p = 0
        while p + 18 <= len(buf):
            if buf[p:p + 3] != b"\x1f\x8b\x08":
                break
            xlen = struct.unpack_from("<H", buf, p + 10)[0]
            extra = buf[p + 12:p + 12 + xlen]
            bsize = None
            q = 0
            while q + 4 <= len(extra):
                si1, si2, slen = struct.unpack_from("<BBH", extra, q)
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack_from("<H", extra, q + 4)[0] + 1
                    break
                q += 4 + slen
            if bsize is None or p + bsize > len(buf):
                break
            try:
                dec = zlib.decompress(buf[p:p + bsize], 16 + 15)
            except zlib.error:
                break
            out.append((base_offset + p, dec))
            p += bsize
        return out

    def fetch_positions(self, chrom, positions, cache_path=None):
        """按 tabix 线性索引，对多个 1-based 目标位置做最小字节范围提取。
        返回 {pos1: line}。每个位置只需约 3 个 BGZF 块（~48KB 压缩）。"""
        idx = self.load_index(cache_path)
        if chrom not in idx["refs"]:
            return {}
        ioff = idx["refs"][chrom]["ioff"]
        targets = set(int(p) for p in positions)
        ranges = []
        for p in targets:
            i = max(0, min((p - 1) // 16384, len(ioff) - 1))
            coff = ioff[i] >> 16
            if coff == 0 and i > 0:
                coff = ioff[i - 1] >> 16
            ranges.append((coff, coff + 98303))
        ranges.sort()
        merged = []
        for s, e in ranges:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        col_seq, col_beg = idx["col_seq"], idx["col_beg"]
        chrom_b = chrom.encode("ascii")
        found = {}
        for s, e in merged:
            raw = self.get_range(s, min(e, self.size() - 1))
            for _, dec in self._blocks_from_bytes(raw, s):
                for line in dec.splitlines():
                    a = line.split(b"\t")
                    if len(a) <= max(col_seq, col_beg):
                        continue
                    if a[col_seq - 1] != chrom_b:
                        continue
                    try:
                        pos1 = int(a[col_beg - 1])
                    except ValueError:
                        continue
                    if pos1 in targets:
                        found[pos1] = line.decode("utf-8", errors="replace")
        return found

    def fetch_positions_bins(self, chrom, positions, cache_path=None, max_workers=1):
        """按标准 tabix bin 索引精确提取目标 1-based 位置所在压缩块（适用于 1000G VCF 等密集文件）。
        返回 {pos1: line}。max_workers>1 时并行请求各压缩区间。"""
        idx = self.load_index(cache_path)
        if chrom not in idx["refs"]:
            return {}
        bins = idx["refs"][chrom]["bins"]
        targets = set(int(p) for p in positions)
        ranges = []
        for p in targets:
            for b in reg2bins(p - 1, p):
                for s, sr, e, er in bins.get(b, []):
                    ranges.append((s, e))
        ranges.sort()
        merged = []
        for s, e in ranges:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        col_seq, col_beg = idx["col_seq"], idx["col_beg"]
        chrom_b = chrom.encode("ascii")
        def _fetch(s, e):
            raw = self.get_range(s, min(e, self.size() - 1))
            return b"".join(dec for _, dec in self._blocks_from_bytes(raw, s))

        texts = []
        if max_workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=max_workers) as ex:
                texts = list(ex.map(lambda se: _fetch(*se), merged))
        else:
            texts = [_fetch(s, e) for s, e in merged]
        found = {}
        for txt in texts:
            for ln in txt.splitlines():
                a = ln.split(b"\t")
                if len(a) <= max(col_seq, col_beg):
                    continue
                if a[col_seq - 1] != chrom_b:
                    continue
                try:
                    pos1 = int(a[col_beg - 1])
                except ValueError:
                    continue
                if pos1 in targets:
                    found[pos1] = ln.decode("utf-8", errors="replace")
        return found

    def header(self):
        """读取文件头（第一条非 # 行之前的注释行）。"""
        idx = self.load_index()
        # 第一个数据块总在文件开头；读取前 128KB 即可覆盖表头
        raw = self.get_range(0, min(131071, self.size() - 1))
        lines = []
        off = 0
        while off + 18 <= len(raw):
            try:
                coffset, bsize, dec = self._block(off)
            except Exception:
                break
            for line in dec.splitlines():
                if line.startswith(b"#") or line.startswith(b"chr\tpos\t"):
                    lines.append(line.decode("utf-8", errors="replace"))
                else:
                    return "\n".join(lines) if lines else None
            off += bsize
        return "\n".join(lines) if lines else None
