# -*- coding: utf-8 -*-
"""
build_db.py — 将 soybean.gff3 + soybean.fna 转换为 sqlite 数据库

用法:
    python3 scripts/build_db.py [--gff3 PATH] [--fasta PATH] [--db PATH]

产出表:
    genes        基因水平注释 (位置/链/描述/祖先ID/GO/结构域)
    transcripts  转录本水平注释 (位置/最长标记/CDS与蛋白长度)
    features     转录本的 CDS / UTR 片段 (按转录方向编号)
    sequences    预抽取的 CDS 与蛋白序列
    chroms       FASTA 字节索引 (由 seqreader 生成)
    meta         构建信息 (版本/时间/统计)

后期新增数据 (表达量/变异/单倍型等) 时，只需新建表并以 gene_id/tx_id 关联。
"""

import argparse
import json
import os
import re
import sqlite3
import sys
import time
from urllib.parse import unquote_plus

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
sys.path.insert(0, PROJ)

from seqreader import index_fasta, GenomeReader  # noqa: E402

DEFAULT_GFF3 = os.path.join(PROJ, "..", "Genome", "soybean.gff3")
DEFAULT_FASTA = os.path.join(PROJ, "..", "Genome", "soybean.fna")
DEFAULT_DB = os.path.join(PROJ, "data", "soybean.db")

# ---------------------------------------------------------------- 常量
STOP = "*"
_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Dbxref 中视为“结构域/家族”的库 (展示时与 GO 分开)
DOMAIN_DBS = {"Pfam", "InterPro", "PANTHER", "Gene3D", "Superfamily",
              "SMART", "Prosite", "PRINTS", "JCVI_TIGRFAMS", "PIR", "HAMAP"}
DBXREF_RE = re.compile(r"^[A-Za-z0-9_\-]+:[A-Za-z0-9_.:%\-]+$")


def translate(cds: str) -> str:
    aa = []
    for i in range(0, len(cds) - len(cds) % 3, 3):
        aa.append(_CODON_TABLE.get(cds[i:i + 3], "X"))
    if len(aa) and aa[-1] == STOP:
        aa.pop()
    return "".join(aa)


# ---------------------------------------------------------------- 解析
def parse_attrs(field: str) -> dict:
    """GFF3 第9列 -> dict；值做 URL 解码 (%2C -> ,)。"""
    out = {}
    for kv in field.split(";"):
        if not kv:
            continue
        key, _, val = kv.partition("=")
        out[key] = unquote_plus(val)
    return out


def split_dbxref(raw: str):
    """Dbxref 值里可能夹带未转义逗号，按 `库:登录号` 模式重组。"""
    entries, buf = [], ""
    for tok in raw.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if DBXREF_RE.match(tok):
            if buf:
                entries.append(("note", buf))
                buf = ""
            entries.append(tuple(tok.split(":", 1)))
        else:  # 上一项被逗号截断的描述
            buf = tok if not buf else buf + "," + tok
    if buf:
        entries.append(("note", buf))
    return entries


def parse_go(raw: str):
    if not raw:
        return []
    return [t.strip() for t in raw.split(",") if t.strip().startswith("GO:")]


# Note 里的 "IPR000136 (Oleosin)" / "GO:0012511 (xxx)" 描述模式
DESC_RE = re.compile(
    r"((?:IPR|PTHR)\d+(?:SF\d+)?|GO:\d{7}|PF\d{5}|PS\d{5}|SM\d{6})\s*\(([^)]{2,})\)")


def collect_note_descs(note: str, out: dict) -> None:
    """从 Note 抽取 登录号->描述，累积到全局字典。"""
    for acc, desc in DESC_RE.findall(note or ""):
        desc = desc.strip()
        if acc not in out or len(desc) > len(out[acc]):
            out[acc] = desc


# ---------------------------------------------------------------- 建库
SCHEMA = """
DROP TABLE IF EXISTS genes;
DROP TABLE IF EXISTS transcripts;
DROP TABLE IF EXISTS features;
DROP TABLE IF EXISTS sequences;
DROP TABLE IF EXISTS exons;
DROP TABLE IF EXISTS introns;
DROP TABLE IF EXISTS promoters;
DROP TABLE IF EXISTS gseq;
DROP TABLE IF EXISTS pseq;
DROP TABLE IF EXISTS meta;

CREATE TABLE genes (
    gene_id   TEXT PRIMARY KEY,
    chrom     TEXT NOT NULL,
    start     INTEGER NOT NULL,
    end       INTEGER NOT NULL,
    strand    TEXT NOT NULL,
    note      TEXT,
    ancestor  TEXT,
    domains   TEXT,          -- JSON: [[db, acc], ...]
    go_terms  TEXT           -- JSON: ["GO:0003677", ...]
);
CREATE TABLE transcripts (
    tx_id      TEXT PRIMARY KEY,
    gene_id    TEXT NOT NULL,
    chrom      TEXT NOT NULL,
    start      INTEGER NOT NULL,
    end        INTEGER NOT NULL,
    strand     TEXT NOT NULL,
    longest    INTEGER DEFAULT 0,
    pacid      TEXT,
    note       TEXT,
    domains    TEXT,         -- JSON
    go_terms   TEXT,         -- JSON
    cds_len    INTEGER,
    prot_len   INTEGER,
    n_exons    INTEGER,
    n_cdss     INTEGER
);
CREATE TABLE features (
    tx_id  TEXT NOT NULL,
    ftype  TEXT NOT NULL,    -- CDS / five_prime_UTR / three_prime_UTR
    rank   INTEGER NOT NULL, -- 按转录方向从 1 开始
    start  INTEGER NOT NULL,
    end    INTEGER NOT NULL,
    phase  INTEGER
);
CREATE TABLE sequences (
    tx_id   TEXT PRIMARY KEY,
    cds     TEXT,
    protein TEXT
);
CREATE TABLE exons (
    tx_id  TEXT NOT NULL,
    rank   INTEGER NOT NULL,   -- 转录方向编号 (负链=从右向左)
    start  INTEGER NOT NULL,
    end    INTEGER NOT NULL,
    length INTEGER NOT NULL,   -- bp
    PRIMARY KEY (tx_id, rank)
);
CREATE TABLE introns (
    tx_id  TEXT NOT NULL,
    rank   INTEGER NOT NULL,
    start  INTEGER NOT NULL,
    end    INTEGER NOT NULL,
    length INTEGER NOT NULL,
    PRIMARY KEY (tx_id, rank)
);
CREATE TABLE promoters (
    tx_id  TEXT PRIMARY KEY,
    chrom  TEXT NOT NULL,
    strand TEXT NOT NULL,
    start  INTEGER NOT NULL,   -- 基因组坐标 (含边界截断)
    end    INTEGER NOT NULL,
    length INTEGER NOT NULL    -- 实际 bp, 染色体末端可能 < 2000
);
CREATE TABLE IF NOT EXISTS domain_names (
    acc  TEXT PRIMARY KEY,    -- 结构域登录号 (IPR../PF../PTHR.. 等)
    db   TEXT,
    name TEXT
);                                  -- ^ 注意: 不在 DROP 列表, 重建库时保留
CREATE TABLE gseq (
    gene_id TEXT PRIMARY KEY,
    region  BLOB NOT NULL     -- 基因全区间序列(正链), zlib 压缩
);
CREATE TABLE pseq (
    tx_id TEXT PRIMARY KEY,
    seq   BLOB NOT NULL       -- 启动子序列(链感知), zlib 压缩
);
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);
CREATE INDEX idx_tx_gene   ON transcripts(gene_id);
CREATE INDEX idx_feat_tx   ON features(tx_id);
CREATE INDEX idx_gene_pos  ON genes(chrom, start, end);
CREATE INDEX idx_exon_tx   ON exons(tx_id);
CREATE INDEX idx_intron_tx ON introns(tx_id);
"""


def parse_gff3(conn: sqlite3.Connection, gff3_path: str):
    t0 = time.time()
    size = os.path.getsize(gff3_path)
    cur = conn.cursor()
    genes, txs = [], {}          # txs: tx_id -> row dict + feature list
    note_desc = {}               # 全局 登录号 -> 描述 (来自 Note)
    done = 0
    n_gene = n_tx = 0

    # 预载已整合进库的名称表 (重建后保留), 使描述不随重建丢失
    try:
        for acc, nm in conn.execute(
                "SELECT acc, name FROM domain_names"):
            note_desc[acc] = nm
        if note_desc:
            print(f"[gff3] 从 domain_names 表预载名称 {len(note_desc):,} 条",
                  flush=True)
    except sqlite3.OperationalError:
        pass

    with open(gff3_path, encoding="utf-8") as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("#") or not line.strip():
                continue
            done += 1
            if done % 100000 == 0:
                print(f"[gff3] 已处理 {done:,} 行 "
                      f"(基因 {n_gene:,} / 转录本 {n_tx:,}), "
                      f"用时 {time.time()-t0:.0f}s", flush=True)

            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                print(f"[gff3][警告] 第 {lineno} 行列数异常，跳过", flush=True)
                continue
            chrom, source, ftype, start, end, score, strand, phase, attr = f
            start, end = int(start), int(end)
            a = parse_attrs(attr)
            gid = a.get("ID", "")

            if ftype == "gene":
                n_gene += 1
                note = a.get("Note", "")
                collect_note_descs(note, note_desc)
                dbx = [e for e in split_dbxref(a.get("Dbxref", ""))
                       if e[0] in DOMAIN_DBS]
                genes.append([gid, chrom, start, end, strand,
                              note, a.get("ancestorIdentifier", ""),
                              dbx,
                              parse_go(a.get("Ontology_term", ""))])

            elif ftype == "mRNA":
                n_tx += 1
                parent = a.get("Parent", "")
                note = a.get("Note", "")
                collect_note_descs(note, note_desc)
                dbx = [e for e in split_dbxref(a.get("Dbxref", ""))
                       if e[0] in DOMAIN_DBS]
                txs[gid] = {
                    "row": [gid, parent, chrom, start, end, strand,
                            1 if a.get("longest") else 0, a.get("pacid", ""),
                            note,
                            dbx,
                            parse_go(a.get("Ontology_term", "")),
                            None, None, None, None],
                    "feats": [],
                }

            elif ftype in ("CDS", "five_prime_UTR", "three_prime_UTR"):
                parent = a.get("Parent", "")
                rec = txs.get(parent)
                if rec is None:
                    # 极少数 feature 挂在非 mRNA (如 pseudogenic transcript) 下
                    if ftype == "CDS" and done % 100000 == 0:
                        print(f"[gff3][提示] 第 {lineno} 行 Parent={parent} "
                              f"无对应 mRNA，跳过", flush=True)
                    continue
                rec["feats"].append((parent, ftype, start, end,
                                     int(phase) if phase != "." else None,
                                     strand))
            else:
                print(f"[gff3][提示] 未识别的 feature 类型 '{ftype}' "
                      f"(第 {lineno} 行)", flush=True)

    # 用 Note 描述回填 domains 登录号, 序列化为 JSON
    def dump_domains(items):
        out = []
        for db, acc in items:
            desc = note_desc.get(acc, "")
            out.append([db, acc, desc])
        return json.dumps(out, ensure_ascii=False)

    for g in genes:                       # g[7]=domains, g[8]=go
        g[7], g[8] = dump_domains(g[7]), json.dumps(g[8], ensure_ascii=False)
    cur.executemany("INSERT INTO genes VALUES (?,?,?,?,?,?,?,?,?)",
                    (tuple(g) for g in genes))
    print(f"[gff3] 写入 genes 表: {len(genes):,} 行 "
          f"(Note 描述映射 {len(note_desc):,} 条)", flush=True)

    for rec in txs.values():              # row[9]=domains, row[10]=go
        rec["row"][9] = dump_domains(rec["row"][9])
        rec["row"][10] = json.dumps(rec["row"][10], ensure_ascii=False)

    # 排序 feature（按转录方向）并编号 rank
    feat_rows = []
    for tx_id, rec in txs.items():
        strand = rec["row"][5]
        rec["feats"].sort(key=lambda x: x[2] if strand == "+" else -x[2])
        for rank, (pid, ftype, s, e, ph, st) in enumerate(rec["feats"], 1):
            feat_rows.append((pid, ftype, rank, s, e, ph))
    cur.executemany("INSERT INTO features VALUES (?,?,?,?,?,?)", feat_rows)
    print(f"[gff3] 写入 features 表: {len(feat_rows):,} 行", flush=True)

    # Note 挖到的描述沉淀进名称表, 供后续重建复用
    def _guess_db(acc):
        head = acc.split(":", 1)[0]
        for pref, name in (("IPR", "InterPro"), ("PF", "Pfam"),
                           ("PTHR", "PANTHER"), ("GO", "GO"),
                           ("PS", "Prosite"), ("SM", "SMART"),
                           ("SSF", "Superfamily")):
            if head.startswith(pref):
                return name
        return head
    cur.executemany(
        "INSERT INTO domain_names(acc, db, name) VALUES (?,?,?) "
        "ON CONFLICT(acc) DO UPDATE SET name=excluded.name "
        "WHERE length(excluded.name) > length(domain_names.name)",
        [(a, _guess_db(a), n) for a, n in note_desc.items() if n])

    conn.commit()
    print(f"[gff3] 解析完成: 基因 {n_gene:,}, 转录本 {n_tx:,}, "
          f"名称表 {len(note_desc):,} 条, 用时 {time.time()-t0:.1f}s",
          flush=True)
    return genes, txs


def extract_sequences(conn, txs, fasta_path):
    """为每个转录本拼接 CDS、翻译蛋白，并写入 transcripts/sequences 表；
    同时落库结构信息: exons(外显子并集)/introns(内含子)/promoters(启动子区间)。"""
    t0 = time.time()
    reader = GenomeReader(conn, fasta_path)
    cur = conn.cursor()

    chrom_len = dict(conn.execute("SELECT seqid, length FROM chroms"))
    PROM_LEN = 2000

    tx_rows, seq_rows = [], []
    exon_rows, intron_rows, prom_rows = [], [], []
    warn = no_prom = 0
    for i, (tx_id, rec) in enumerate(txs.items(), 1):
        if i % 10000 == 0:
            print(f"[seq] CDS 抽取 {i:,}/{len(txs):,} "
                  f"(用时 {time.time()-t0:.0f}s)", flush=True)
        row = rec["row"]
        gene_id, chrom, start, end, strand = row[1], row[2], row[3], row[4], row[5]
        feats = rec["feats"]
        cds_blocks = [f for f in feats if f[1] == "CDS"]
        utr_blocks = [f for f in feats if f[1] != "CDS"]

        if cds_blocks:
            cds = "".join(reader.fetch(chrom, f[2], f[3], strand=strand)
                          for f in cds_blocks)
            # 转录方向上第一段的 phase 应为 0，否则给出警告
            if cds_blocks[0][4] not in (0, None):
                warn += 1
            protein = translate(cds)
        else:
            cds, protein = "", ""

        exons = _merge_exons(cds_blocks + utr_blocks)   # 基因组升序
        if strand == "-":
            exons = exons[::-1]                          # 转为转录方向
        tx_rows.append(row[:11] + [len(cds), len(protein), len(exons),
                                   len(cds_blocks)])
        seq_rows.append((tx_id, cds, protein))

        # ---- 外显子 (rank 按转录方向) ----
        for rank, (s, e) in enumerate(exons, 1):
            exon_rows.append((tx_id, rank, s, e, e - s + 1))

        # ---- 内含子 = 相邻外显子间空隙 ----
        for rank in range(len(exons) - 1):
            (s1, e1), (s2, e2) = exons[rank], exons[rank + 1]
            gs, ge = (e1 + 1, s2 - 1) if strand == "+" else (e2 + 1, s1 - 1)
            if gs <= ge:
                intron_rows.append((tx_id, rank + 1, gs, ge, ge - gs + 1))

        # ---- 启动子区间 (链感知, 染色体边界截断) ----
        clen = chrom_len.get(chrom, 0)
        if strand == "+":
            ps, pe = max(start - PROM_LEN, 1), start - 1
        else:
            ps, pe = end + 1, min(end + PROM_LEN, clen)
        if ps <= pe:
            prom_rows.append((tx_id, chrom, strand, ps, pe, pe - ps + 1))
        else:
            no_prom += 1

    if warn:
        print(f"[seq][警告] {warn} 个转录本首个 CDS 段 phase != 0", flush=True)
    cur.executemany("INSERT INTO transcripts VALUES (" +
                    ",".join("?" * 15) + ")", tx_rows)
    cur.executemany("INSERT INTO sequences VALUES (?,?,?)", seq_rows)
    for table, rows in (("exons", exon_rows), ("introns", intron_rows),
                        ("promoters", prom_rows)):
        cur.executemany(f"INSERT INTO {table} VALUES "
                        f"({','.join('?' * len(rows[0]))})", rows)
        print(f"[seq] 写入 {table} 表: {len(rows):,} 行", flush=True)
    if no_prom:
        print(f"[seq][提示] {no_prom} 个转录本位于染色体末端，无完整启动子区间",
              flush=True)
    conn.commit()
    reader.close()
    print(f"[seq] 序列抽取完成: {len(seq_rows):,} 条, "
          f"用时 {time.time()-t0:.1f}s", flush=True)


def store_seq_blobs(conn, genes, fasta_path):
    """把基因区间(正链)与启动子(链感知)序列 zlib 压缩入库，
    使运行时服务不依赖 .fna 文件。"""
    import zlib
    t0 = time.time()
    reader = GenomeReader(conn, fasta_path)
    cur = conn.cursor()

    rows, raw = [], 0
    for i, g in enumerate(genes, 1):
        gid, chrom, s, e = g[0], g[1], g[2], g[3]
        seq = reader.fetch(chrom, s, e)
        raw += len(seq)
        rows.append((gid, zlib.compress(seq.encode("ascii"), 6)))
        if i % 5000 == 0:
            cur.executemany("INSERT INTO gseq VALUES (?,?)", rows)
            rows.clear()
            print(f"[gseq] {i:,}/{len(genes):,} 基因, "
                  f"用时 {time.time()-t0:.0f}s", flush=True)
    if rows:
        cur.executemany("INSERT INTO gseq VALUES (?,?)", rows)
    conn.commit()
    print(f"[gseq] 完成 {len(genes):,} 条 / 原始 {raw/1e6:.0f} Mb, "
          f"用时 {time.time()-t0:.1f}s", flush=True)

    t1 = time.time()
    rows, n, raw = [], 0, 0
    for tx_id, chrom, strand, s, e in conn.execute(
            "SELECT tx_id, chrom, strand, start, end FROM promoters"):
        seq = reader.fetch(chrom, s, e, strand=strand)
        raw += len(seq)
        rows.append((tx_id, zlib.compress(seq.encode("ascii"), 6)))
        n += 1
        if n % 20000 == 0:
            cur.executemany("INSERT INTO pseq VALUES (?,?)", rows)
            rows.clear()
            print(f"[pseq] {n:,} 条启动子, 用时 {time.time()-t1:.0f}s",
                  flush=True)
    if rows:
        cur.executemany("INSERT INTO pseq VALUES (?,?)", rows)
    conn.commit()
    reader.close()
    print(f"[pseq] 完成 {n:,} 条 / 原始 {raw/1e6:.0f} Mb, "
          f"用时 {time.time()-t1:.1f}s", flush=True)


def _merge_exons(blocks):
    """CDS+UTR 区间取并集 => 近似外显子 (输入已按转录方向排序)。"""
    ivs = sorted((min(s, e), max(s, e)) for _, _, s, e, _, _ in blocks)
    merged = []
    for s, e in ivs:
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def main():
    ap = argparse.ArgumentParser(description="GFF3+FASTA -> sqlite")
    ap.add_argument("--gff3", default=os.path.abspath(DEFAULT_GFF3))
    ap.add_argument("--fasta", default=os.path.abspath(DEFAULT_FASTA))
    ap.add_argument("--db", default=os.path.abspath(DEFAULT_DB))
    args = ap.parse_args()

    for p, name in ((args.gff3, "GFF3"), (args.fasta, "FASTA")):
        if not os.path.isfile(p):
            sys.exit(f"[错误] {name} 文件不存在: {p}")
    os.makedirs(os.path.dirname(args.db), exist_ok=True)
    print(f"[build] GFF3  : {args.gff3}")
    print(f"[build] FASTA : {args.fasta}")
    print(f"[build] 数据库: {args.db}\n", flush=True)

    t0 = time.time()
    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA)

    print("== 第 1 步: 解析 GFF3 ==", flush=True)
    genes, txs = parse_gff3(conn, args.gff3)

    print("\n== 第 2 步: 扫描 FASTA 建字节索引 ==", flush=True)
    index_fasta(args.fasta, conn)

    print("\n== 第 3 步: 抽取 CDS / 翻译蛋白 ==", flush=True)
    extract_sequences(conn, txs, args.fasta)

    print("\n== 第 4 步: 基因区间/启动子序列压缩入库 ==", flush=True)
    store_seq_blobs(conn, genes, args.fasta)

    # 元信息
    version = ""
    with open(args.gff3, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##annot-version"):
                version = line.split(None, 1)[1].strip()
            elif not line.startswith("#"):
                break
    conn.execute("INSERT INTO meta VALUES ('annot_version', ?)", (version,))
    conn.execute("INSERT INTO meta VALUES ('built_at', ?)",
                 (time.strftime("%Y-%m-%d %H:%M:%S"),))
    conn.execute("INSERT INTO meta VALUES ('n_genes', ?)", (len(genes),))
    conn.execute("INSERT INTO meta VALUES ('n_tx', ?)", (len(txs),))
    conn.commit()
    conn.close()

    db_mb = os.path.getsize(args.db) / 1e6
    print(f"\n[完成] 数据库 {args.db} ({db_mb:.1f} MB), "
          f"总用时 {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
