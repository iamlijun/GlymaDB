# -*- coding: utf-8 -*-
"""
import_grn.py — 将 soybean_GRN.txt (DAP-seq 等整合的 TF->靶基因调控网络) 导入 sqlite

增量导入：只重建 grn_edges 表，不动其他数据，可反复重跑。
用法:
    python3 scripts/import_grn.py [--grn PATH] [--db PATH]
"""

import argparse
import os
import sqlite3
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
DEFAULT_GRN = os.path.abspath(os.path.join(PROJ, "..", "Genome", "soybean_GRN.txt"))
DEFAULT_DB = os.path.join(PROJ, "data", "soybean.db")

SCHEMA = """
DROP TABLE IF EXISTS grn_edges;
CREATE TABLE grn_edges (
    tf      TEXT NOT NULL,   -- 转录因子
    target  TEXT NOT NULL,   -- 靶基因
    genie3  REAL DEFAULT 0,  -- GENIE3 重要性
    pcc     REAL DEFAULT 0,  -- 共表达相关系数
    ccoe    REAL DEFAULT 0,
    atdap   INTEGER DEFAULT 0,  -- 拟南芥 DAP-seq 证据
    soydap  INTEGER DEFAULT 0,  -- 大豆 DAP-seq 证据
    pwm     INTEGER DEFAULT 0,
    ocr     REAL DEFAULT 0,
    weight  REAL DEFAULT 0,     -- 综合权重
    PRIMARY KEY (tf, target)
);
CREATE INDEX idx_grn_tf     ON grn_edges(tf, weight DESC);
CREATE INDEX idx_grn_target ON grn_edges(target, weight DESC);
"""


def main():
    ap = argparse.ArgumentParser(description="GRN txt -> sqlite grn_edges")
    ap.add_argument("--grn", default=DEFAULT_GRN)
    ap.add_argument("--db", default=DEFAULT_DB)
    args = ap.parse_args()

    if not os.path.isfile(args.grn):
        sys.exit(f"[错误] 文件不存在: {args.grn}")
    if not os.path.isfile(args.db):
        sys.exit(f"[错误] 数据库不存在，请先运行 build_db.py: {args.db}")

    size = os.path.getsize(args.grn)
    t0 = time.time()
    conn = sqlite3.connect(args.db)
    cur = conn.cursor()
    cur.executescript(SCHEMA)
    cur.execute("DELETE FROM meta WHERE key LIKE 'grn_%'")

    print(f"[grn] 导入 {args.grn} ({size/1e6:.0f} MB)", flush=True)
    n = skipped = 0
    tfs, targets = set(), set()
    rows = []
    with open(args.grn, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        need = ["TF", "gene", "GENIE3", "PCC", "cCOE",
                "AtDAP", "SoyDAP", "PWM", "OCR", "weight"]
        if not all(k in idx for k in need):
            sys.exit(f"[错误] 表头缺少列: {[k for k in need if k not in idx]}")
        for lineno, line in enumerate(fh, 2):
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                skipped += 1
                continue
            tf, tgt = f[idx["TF"]], f[idx["gene"]]
            if not tf or not tgt:
                skipped += 1
                continue
            try:
                rows.append((tf, tgt,
                             float(f[idx["GENIE3"]] or 0),
                             float(f[idx["PCC"]] or 0),
                             float(f[idx["cCOE"]] or 0),
                             int(float(f[idx["AtDAP"]] or 0)),
                             int(float(f[idx["SoyDAP"]] or 0)),
                             int(float(f[idx["PWM"]] or 0)),
                             float(f[idx["OCR"]] or 0),
                             float(f[idx["weight"]] or 0)))
            except ValueError:
                skipped += 1
                continue
            n += 1
            if n % 250000 == 0:
                cur.executemany("INSERT OR IGNORE INTO grn_edges "
                                "VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
                rows.clear()
                print(f"[grn] 已导入 {n:,} 行 ({n/2.48e6*100:.0f}%), "
                      f"用时 {time.time()-t0:.0f}s", flush=True)
    if rows:
        cur.executemany("INSERT OR IGNORE INTO grn_edges "
                        "VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
    conn.commit()

    total = cur.execute("SELECT COUNT(*) FROM grn_edges").fetchone()[0]
    n_tf = cur.execute("SELECT COUNT(DISTINCT tf) FROM grn_edges").fetchone()[0]
    n_tg = cur.execute("SELECT COUNT(DISTINCT target) FROM grn_edges"
                       ).fetchone()[0]
    unknown = cur.execute(
        "SELECT COUNT(DISTINCT tf) FROM grn_edges e WHERE NOT EXISTS "
        "(SELECT 1 FROM genes g WHERE g.gene_id = e.tf)").fetchone()[0]
    for k, v in (("grn_edges", total), ("grn_tf_count", n_tf),
                 ("grn_target_count", n_tg),
                 ("grn_source", os.path.basename(args.grn)),
                 ("grn_imported_at", time.strftime("%Y-%m-%d %H:%M:%S"))):
        cur.execute("INSERT INTO meta VALUES (?,?)", (str(k), str(v)))
    conn.commit()
    conn.close()

    db_mb = os.path.getsize(args.db) / 1e6
    print(f"\n[完成] 边 {total:,}（跳过异常行 {skipped:,}）| "
          f"TF {n_tf:,} 个 | 靶基因 {n_tg:,} 个 | 库中不存在的 TF {unknown:,}",
          flush=True)
    print(f"[完成] 数据库 {db_mb:.0f} MB, 用时 {time.time()-t0:.0f}s",
          flush=True)


if __name__ == "__main__":
    main()
