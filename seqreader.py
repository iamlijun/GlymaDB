# -*- coding: utf-8 -*-
"""
seqreader.py — 大豆参考基因组 (soybean.fna) 的随机读取模块

不依赖 samtools/pysam：在 build_db.py 中一次性扫描 FASTA，把每条序列的
字节偏移、行长等信息存入 sqlite 的 chroms 表，本模块据此做 O(1) 定位，
按需读取任意 [start, end] 区间的序列（1-based, inclusive）。

供 build_db.py 与 app.py 共同使用。
"""

import os
import sqlite3

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """反向互补"""
    return seq.translate(_COMP)[::-1]


def read_line_layout(fasta_path: str, probe_bytes: int = 1 << 16):
    """探测 FASTA 每条序列行的碱基数与行字节数（含换行符）。
    假设:各序列行等长(除每段最后一行),这是 Phytozome/NCBI 输出的惯例。"""
    line_len = line_bytes = None
    with open(fasta_path, "rb") as fh:
        header_seen = False
        while True:
            line = fh.readline()
            if not line:
                break
            if line.startswith(b">"):
                header_seen = True
                continue
            if not header_seen:
                break
            stripped = line.rstrip(b"\r\n")
            eol = len(line) - len(stripped)
            if eol == 0:          # 文件无换行结尾的行(罕见)：整段一行
                continue
            line_len = len(stripped)
            line_bytes = len(line)
            break
    if line_len is None or line_bytes is None:
        raise RuntimeError("无法探测 FASTA 行结构，请检查文件是否合法")
    return line_len, line_bytes


def index_fasta(fasta_path: str, conn: sqlite3.Connection,
                progress_every: int = 5) -> None:
    """扫描 FASTA 建索引并写入 chroms 表；返回 (行数, 总碱基)。"""
    import time
    line_len, line_bytes = read_line_layout(fasta_path)
    size = os.path.getsize(fasta_path)
    print(f"[seqreader] 行结构: {line_len} bp/行, {line_bytes} 字节/行, "
          f"文件大小 {size/1e9:.2f} GB", flush=True)

    cur = conn.cursor()
    cur.executescript("""
        DROP TABLE IF EXISTS chroms;
        CREATE TABLE chroms (
            seqid      TEXT PRIMARY KEY,
            length     INTEGER NOT NULL,
            offset     INTEGER NOT NULL,  -- 首个碱基的字节偏移
            line_len   INTEGER NOT NULL,
            line_bytes INTEGER NOT NULL
        );
    """)

    t0 = time.time()
    n = total = 0
    cur_seqid = cur_offset = None
    cur_len = 0

    with open(fasta_path, "rb") as fh:
        pos = 0
        for raw in fh:
            if raw.startswith(b">"):
                if cur_seqid is not None:
                    cur.execute("INSERT INTO chroms VALUES (?,?,?,?,?)",
                                (cur_seqid, cur_len, cur_offset,
                                 line_len, line_bytes))
                    n += 1
                    total += cur_len
                    if n % progress_every == 0:
                        pct = pos / size * 100
                        print(f"[seqreader] 已索引 {n} 条序列, "
                              f"{total/1e6:.1f} Mb, 进度 {pct:.1f}%, "
                              f"用时 {time.time()-t0:.0f}s", flush=True)
                cur_seqid = raw[1:].split()[0].decode()
                cur_offset = pos + len(raw)
                cur_len = 0
            else:
                cur_len += len(raw.rstrip(b"\r\n"))
            pos += len(raw)

    if cur_seqid is not None:                      # 最后一条
        cur.execute("INSERT INTO chroms VALUES (?,?,?,?,?)",
                    (cur_seqid, cur_len, cur_offset, line_len, line_bytes))
        n += 1
        total += cur_len

    conn.commit()
    print(f"[seqreader] 索引完成: {n} 条序列, 共 {total/1e6:.1f} Mb, "
          f"用时 {time.time()-t0:.1f}s", flush=True)


class GenomeReader:
    """按坐标从 FASTA 读取序列；构造时从 chroms 表加载索引到内存。"""

    def __init__(self, conn: sqlite3.Connection, fasta_path: str):
        self.fasta_path = fasta_path
        self.info = {r[0]: (r[1], r[2], r[3], r[4]) for r in conn.execute(
            "SELECT seqid, length, offset, line_len, line_bytes FROM chroms")}
        self._fh = None

    def _handle(self):
        if self._fh is None:
            self._fh = open(self.fasta_path, "rb")
        return self._fh

    def close(self):
        if self._fh:
            self._fh.close()
            self._fh = None

    def fetch(self, seqid: str, start: int, end: int, strand: str = "+") -> str:
        """1-based inclusive 区间读取；strand='-' 时返回反向互补。"""
        if seqid not in self.info:
            raise KeyError(f"序列名不存在: {seqid}")
        length, offset, line_len, line_bytes = self.info[seqid]
        start, end = int(start), int(end)
        if start > end:
            start, end = end, start
        start = max(start, 1)
        end = min(end, length)
        if length == 0 or start > length:
            return ""

        fh = self._handle()
        first = (start - 1) // line_len          # 起始碱基所在行号(0-based)
        last = (end - 1) // line_len             # 结束碱基所在行号
        start_col = (start - 1) % line_len
        end_col = (end - 1) % line_len

        fh.seek(offset + first * line_bytes)
        raw = fh.read((last - first + 1) * line_bytes)
        lines = [ln.rstrip(b"\r") for ln in raw.split(b"\n")]
        # 末行可能因读取长度多余而为空，剔除
        while lines and lines[-1] == b"":
            lines.pop()

        if first == last:
            chunk = lines[0][start_col:end_col + 1] if lines else b""
        else:
            pieces = [lines[0][start_col:]] if lines else []
            pieces.extend(lines[1:max(last - first, 1)])   # 中间完整行
            if len(lines) > last - first:                   # 末行截取
                pieces.append(lines[last - first][:end_col + 1])
            chunk = b"".join(pieces)

        sub = chunk.decode("ascii", errors="replace")
        if strand == "-":
            sub = revcomp(sub)
        return sub.upper()
