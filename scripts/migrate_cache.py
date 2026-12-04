# -*- coding: utf-8 -*-
"""migrate_cache.py — 把 data/domain_names.json 迁入 sqlite domain_names 表"""
import json
import os
import sqlite3

HERE = os.path.dirname(os.path.abspath(__file__))
db = os.path.join(HERE, "..", "data", "soybean.db")
cache = os.path.join(HERE, "..", "data", "domain_names.json")

with open(cache, encoding="utf-8") as fh:
    names = json.load(fh)

conn = sqlite3.connect(db)
conn.execute("CREATE TABLE IF NOT EXISTS domain_names ("
             "acc TEXT PRIMARY KEY, db TEXT, name TEXT)")
conn.executemany(
    "INSERT INTO domain_names VALUES (?,?,?) ON CONFLICT(acc) DO UPDATE "
    "SET name=excluded.name",
    [(a, "Pfam" if a.startswith("PF") else "", n) for a, n in names.items()])
conn.commit()
n = conn.execute("SELECT COUNT(*) FROM domain_names").fetchone()[0]
conn.close()
print(f"[迁移] json {len(names):,} 条 -> domain_names 表现有 {n:,} 条")
