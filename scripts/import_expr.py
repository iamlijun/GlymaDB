# -*- coding: utf-8 -*-
"""
import_expr.py — 导入 SoyOD eFP 表达谱矩阵 (soyod_efp_fpkm_W82.a4.tsv)

产出表 (增量, 可反复重跑, 不影响其他表):
    tissues    组织/样品定义 (id, name, grp 大类, stage 时期编号, color)
    expression 基因×组织 FPKM 长表 (NA 缺失不入库)
    meta       expr_* 统计

用法: python3 scripts/import_expr.py [--tsv PATH] [--db PATH]
"""

import argparse
import os
import sqlite3
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
DEFAULT_TSV = os.path.abspath(
    os.path.join(PROJ, "..", "soyod_efp_crawler", "soyod_efp_fpkm_W82.a4.tsv"))
DEFAULT_DB = os.path.join(PROJ, "data", "soybean.db")

# 组织大类 -> (中文名, 颜色) ；前缀匹配 name.split("-")[0]
GROUP_STYLE = {
    "root":          ("Root",        "#795548"),
    "stem":          ("Stem",        "#a1887f"),
    "leaf":          ("Leaf",        "#66bb6a"),
    "leafbud":       ("Leaf bud",    "#9ccc65"),
    "shoot_meristem": ("Shoot apex", "#ab47bc"),
    "cotyledon":     ("Cotyledon",   "#26a69a"),
    "flo":           ("Flower",      "#ec407a"),
    "pod":           ("Pod",         "#c0ca33"),
    "podseed":       ("Seed in pod", "#ffb300"),
    "seed":          ("Seed",        "#ff7043"),
}
# 展示顺序（图表 x 轴）；不在列表内的排最后
GROUP_ORDER = ["root", "stem", "leaf", "leafbud", "shoot_meristem",
               "cotyledon", "flo", "pod", "podseed", "seed"]

SCHEMA = """
DROP TABLE IF EXISTS expression;
DROP TABLE IF EXISTS tissues;
CREATE TABLE tissues (
    id    INTEGER PRIMARY KEY,
    name  TEXT NOT NULL,      -- 原始列名, 如 podseed-1
    grp   TEXT NOT NULL,      -- 大类 key, 如 podseed
    label TEXT NOT NULL,      -- 展示名 Seed in pod
    stage INTEGER,            -- -1 或时期编号
    color TEXT NOT NULL,
    ord   INTEGER NOT NULL    -- 展示排序 (grp序*100+stage)
);
CREATE TABLE expression (
    gene_id   TEXT NOT NULL,
    tissue_id INTEGER NOT NULL,
    fpkm      REAL NOT NULL,
    PRIMARY KEY (gene_id, tissue_id)
);
CREATE INDEX idx_expr_gene ON expression(gene_id);
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", default=DEFAULT_TSV)
    ap.add_argument("--db", default=DEFAULT_DB)
    args = ap.parse_args()
    for p, n in ((args.tsv, "TSV"), (args.db, "数据库")):
        if not os.path.isfile(p):
            sys.exit(f"[错误] {n}不存在: {p}")

    t0 = time.time()
    conn = sqlite3.connect(args.db)
    cur = conn.cursor()
    cur.executescript(SCHEMA)

    with open(args.tsv, encoding="utf-8") as fh:
        comment = fh.readline().strip()
        header = fh.readline().rstrip("\n").split("\t")
        names = header[1:]
        print(f"[expr] 组织 {len(names)} 个: {', '.join(names)}", flush=True)
        for tid, name in enumerate(names, 1):
            grp = name.split("-")[0] if "-" in name else name
            label, color = GROUP_STYLE.get(grp, (grp, "#90a4ae"))
            stage = int(name.split("-")[1]) if "-" in name and \
                name.split("-")[1].isdigit() else -1
            ordn = (GROUP_ORDER.index(grp) if grp in GROUP_ORDER
                    else len(GROUP_ORDER)) * 100 + (stage if stage >= 0 else 0)
            cur.execute("INSERT INTO tissues VALUES (?,?,?,?,?,?,?)",
                        (tid, name, grp, label, stage, color, ordn))
        conn.commit()

        rows, n_gene, n_val, n_na, n_all_na = [], 0, 0, 0, 0
        for lineno, line in enumerate(fh, 3):
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0].startswith("Glyma"):
                continue
            gid = f[0]
            n_gene += 1
            hit = 0
            for tid in range(1, len(names) + 1):
                v = f[tid] if tid < len(f) else "NA"
                if v == "NA" or v == "":
                    n_na += 1
                    continue
                try:
                    rows.append((gid, tid, float(v)))
                    n_val += 1
                    hit += 1
                except ValueError:
                    n_na += 1
            if hit == 0:
                n_all_na += 1
            if n_gene % 10000 == 0:
                cur.executemany("INSERT OR IGNORE INTO expression "
                                "VALUES (?,?,?)", rows)
                rows.clear()
                print(f"[expr] 基因 {n_gene:,} | 有效值 {n_val:,} | "
                      f"用时 {time.time()-t0:.0f}s", flush=True)
        if rows:
            cur.executemany("INSERT OR IGNORE INTO expression VALUES (?,?,?)",
                            rows)
        conn.commit()

    for k, v in (("expr_source", os.path.basename(args.tsv)),
                 ("expr_note", comment.lstrip("# ")),
                 ("expr_genes", n_gene - n_all_na),
                 ("expr_values", n_val),
                 ("imported_at", time.strftime("%Y-%m-%d %H:%M:%S"))):
        cur.execute("INSERT INTO meta VALUES (?,?) "
                    "ON CONFLICT(key) DO UPDATE SET value=excluded.value",
                    (k, str(v)))
    conn.commit()
    conn.close()

    db_mb = os.path.getsize(args.db) / 1e6
    print(f"\n[完成] 基因 {n_gene:,} (其中整行无数据 {n_all_na:,}) | "
          f"有效值 {n_val:,} | 缺失 {n_na:,}", flush=True)
    print(f"[完成] 数据库 {db_mb:.0f} MB, 用时 {time.time()-t0:.1f}s",
          flush=True)


if __name__ == "__main__":
    main()
