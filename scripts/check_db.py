# -*- coding: utf-8 -*-
"""check_db.py — 建库质量自检"""
import os
import sqlite3
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from seqreader import GenomeReader, revcomp  # noqa: E402

conn = sqlite3.connect(os.path.join(HERE, "..", "data", "soybean.db"))
conn.row_factory = sqlite3.Row
print("chroms:", conn.execute(
    "SELECT COUNT(*) n, SUM(length) b FROM chroms").fetchone()["n"],
    f"{conn.execute('SELECT SUM(length) FROM chroms').fetchone()[0]/1e6:.1f} Mb")
print("genes:", conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0])
print("txs:", conn.execute("SELECT COUNT(*) FROM transcripts").fetchone()[0])
print("meta:", dict(conn.execute("SELECT key,value FROM meta")))

g = conn.execute("SELECT * FROM genes WHERE gene_id='Glyma.01G000100'").fetchone()
print("\n抽查 Glyma.01G000100:", g["chrom"], g["start"], g["end"],
      g["strand"], (g["note"] or "")[:60])

bad_start = non3 = total = 0
for r in conn.execute("SELECT cds FROM sequences WHERE cds != ''"):
    total += 1
    if not r["cds"].startswith("ATG"):
        bad_start += 1
    if len(r["cds"]) % 3:
        non3 += 1
print(f"有CDS转录本 {total}, 非ATG起始 {bad_start}, CDS长度非3倍数 {non3}")

fa = os.path.join(HERE, "..", "..", "Genome", "soybean.fna")
rd = GenomeReader(conn, fa)
seq = rd.fetch("1", 27344, 27443)

# 独立 ground truth：逐行数碱基
truth, n, keep = [], 0, False
with open(fa) as fh:
    for line in fh:
        if line.startswith(">"):
            if keep:
                break
            keep = line[1:].split()[0] == "1"
            continue
        if keep:
            for ch in line.rstrip("\n"):
                n += 1
                if 27344 <= n <= 27443:
                    truth.append(ch)
print("区间抽取与逐行数一致:", seq == "".join(truth).upper())
print("负链抽取自洽:", rd.fetch("1", 27344, 27443, strand="-") == revcomp(seq))

tx = conn.execute(
    "SELECT protein FROM sequences WHERE tx_id='Glyma.01G000100.1'").fetchone()
print("Glyma.01G000100.1 蛋白前30aa:", tx["protein"][:30],
      "总长", len(tx["protein"]))
rd.close()
