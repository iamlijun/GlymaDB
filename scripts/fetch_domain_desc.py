# -*- coding: utf-8 -*-
"""
fetch_domain_desc.py — 用 EBI InterPro API 回填结构域描述

建库时只能从 GFF Note 挖到 InterPro/GO 的名称；本脚本按 member database
**分页拉取** 各库全部条目的 {登录号: 名称} 映射（每库几十页，几分钟），
再本地匹配回填 sqlite 中 domains 为空的条目。

用法:
    python3 scripts/fetch_domain_desc.py               # 全部库
    python3 scripts/fetch_domain_desc.py --only Pfam PANTHER

可反复重跑；只补空缺，InterPro 里查不到的（如退役库）保持为空。
"""

import argparse
import json
import os
import sqlite3
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

API = "https://www.ebi.ac.uk/interpro/api"
UA = {"User-Agent": "GlymaDB/1.0 (local genome annotation enrichment)"}
PAGE_SIZE = 200

# Dbxref 库名 -> InterPro member database id
# 注意: Gene3D 在 InterPro 的列表 id 是 cathgene3d
DB_ALIAS = {
    "Pfam": "pfam", "PANTHER": "panther", "SMART": "smart",
    "Prosite": "prosite", "PRINTS": "prints", "Gene3D": "cathgene3d",
    "HAMAP": "hamap", "PIR": "pirsf", "InterPro": "interpro",
}
# InterPro 已退役收录、无法查询的库: 保持空描述
NO_API = {"Superfamily": "已并入 CATH (cathgene3d)",
          "JCVI_TIGRFAMS": "TIGRFAMS 已退役，InterPro 不再单列"}


def http_json(url, timeout=45):
    req = urllib.request.Request(url, headers=UA)
    for att in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code in (404, 410):
                return {}                 # 不存在或已彻底退役
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(6 * (att + 1))
                continue
            print(f"[HTTP][警告] {url} -> {e.code}", flush=True)
            return {}
        except Exception:
            time.sleep(4 * (att + 1))
    return {}


def fetch_library_names(lib, cap_pages=None, sleep=0.15):
    """分页拉取 /api/entry/<lib>/ ，返回 {accession: name}。"""
    url = f"{API}/entry/{lib}/?page_size={PAGE_SIZE}"
    names, page = {}, 0
    t0 = time.time()
    while url:
        d = http_json(url)
        if not d:
            print(f"[{lib}] 第 {page+1} 页获取失败，停止该库", flush=True)
            break
        for r in d.get("results", []):
            m = r.get("metadata", {})
            acc = m.get("accession", "")
            nm = _pick_name(m.get("name"))
            if acc and nm:
                names.setdefault(acc.upper(), nm)
        page += 1
        if page % 10 == 0:
            print(f"[{lib}] 已取 {page} 页, {len(names):,} 条名称, "
                  f"用时 {time.time()-t0:.0f}s", flush=True)
        url = d.get("next")
        if cap_pages and page >= cap_pages:
            print(f"[{lib}] 达到 --cap-pages {cap_pages}，提前停止", flush=True)
            break
        time.sleep(sleep)
    print(f"[{lib}] 完成: {len(names):,} 条名称, {page} 页, "
          f"用时 {time.time()-t0:.0f}s", flush=True)
    return names


def collect_pending(conn):
    """返回每表需要回填的行，以及各库唯一空缺登录号统计。"""
    from collections import Counter
    stats = Counter()
    targets = {}
    for table in ("genes", "transcripts"):
        rows = conn.execute(f"SELECT rowid, domains FROM {table}").fetchall()
        targets[table] = rows
        for _, d in rows:
            for item in json.loads(d or "[]"):
                if len(item) < 3 or not item[2]:
                    stats[item[0]] += 1
    return targets, stats


def apply_names(targets):
    """targets: {table: [(rowid, domains_json), ...]} -> {acc: name}"""
    needed = set()
    for rows in targets.values():
        for _, d in rows:
            for item in json.loads(d or "[]"):
                if len(item) < 3 or not item[2]:
                    needed.add(item[1].upper())
    return needed


def sync_names_table(conn, mapping, db_hint=""):
    """名称沉淀进 domain_names 表（重建数据库时由 build_db 预载复用）。"""
    conn.executemany(
        "INSERT INTO domain_names(acc, db, name) VALUES (?,?,?) "
        "ON CONFLICT(acc) DO UPDATE SET name=excluded.name",
        [(a, db_hint, n) for a, n in mapping.items()])
    conn.commit()


def write_back(conn, names):
    """把命中的名称写回两张表；返回 (更新行数, 填充登录号数)。"""
    n_rows = n_acc = 0
    for table in ("genes", "transcripts"):
        rows = conn.execute(
            f"SELECT rowid, domains FROM {table}").fetchall()
        for rid, d in rows:
            items = json.loads(d or "[]")
            if not items:
                continue
            changed = False
            for it in items:
                if len(it) < 3:
                    it.append("")
                if not it[2]:
                    nm = names.get(it[1].upper(), "")
                    if nm:
                        it[2] = nm
                        changed = True
                        n_acc += 1
            if changed:
                conn.execute(
                    f"UPDATE {table} SET domains = ? WHERE rowid = ?",
                    (json.dumps(items, ensure_ascii=False), rid))
                n_rows += 1
        conn.commit()
    return n_rows, n_acc


def _pick_name(nm) -> str:
    """metadata.name 兼容 str / {name,short} / {value} 三种形态。"""
    if isinstance(nm, str):
        return nm.strip()
    if isinstance(nm, dict):
        for k in ("name", "value", "short"):
            v = nm.get(k)
            if isinstance(v, str) and v.strip():
                return v.strip()
    return ""


def fetch_individual(accessions, lib="interpro", workers=8, sleep=0.02):
    """逐条 GET /api/entry/<lib>/<acc>/ （多线程）。返回 {acc: name}。"""
    from concurrent.futures import ThreadPoolExecutor
    from urllib.parse import quote

    def one(acc):
        d = http_json(f"{API}/entry/{lib}/{quote(acc, safe=':/')}/")
        return acc, _pick_name((d.get("metadata") or {}).get("name"))

    out = {}
    accs = sorted(accessions)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for i, (acc, nm) in enumerate(ex.map(one, accs), 1):
            if nm:
                out[acc] = nm
            if i % 300 == 0:
                rate = i / max(time.time() - t0, 1)
                eta = (len(accs) - i) / max(rate, 0.01) / 60
                print(f"[{lib}] 逐条 {i:,}/{len(accs):,} 命中 {len(out):,} "
                      f"({rate:.1f}/s, 剩 {eta:.0f} 分钟)", flush=True)
            time.sleep(sleep)
    print(f"[{lib}] 逐条完成: {len(out):,}/{len(accs):,} 命中, "
          f"用时 {time.time()-t0:.0f}s", flush=True)
    return out


def missing_by_db(conn):
    """返回 {db: set(唯一空缺登录号)}, {db: 处数}。"""
    uniq = defaultdict(set)
    cnt = defaultdict(int)
    for table in ("genes", "transcripts"):
        for (d,) in conn.execute(f"SELECT domains FROM {table}"):
            for it in json.loads(d or "[]"):
                if len(it) < 3 or not it[2]:
                    uniq[it[0]].add(it[1])
                    cnt[it[0]] += 1
    return uniq, cnt


# 唯一空缺低于此值 -> 逐条并发（省去全量分页）
INDIVIDUAL_THRESHOLD = 400


def load_cache(path):
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    return {}


def save_cache(path, names):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(names, fh, ensure_ascii=False)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description="InterPro API 回填结构域描述")
    ap.add_argument("--db", default=None)
    ap.add_argument("--only", nargs="*", default=None,
                    help=f"限定库: {', '.join(DB_ALIAS)}")
    ap.add_argument("--cap-pages", type=int, default=None,
                    help="每库最多页数（调试用）")
    ap.add_argument("--threshold", type=int, default=INDIVIDUAL_THRESHOLD,
                    help="低于此唯一空缺数改用逐条并发查询")
    ap.add_argument("--no-cache", action="store_true",
                    help="忽略并跳过本地名称缓存")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    db = args.db or os.path.join(here, "..", "data", "soybean.db")
    cache_path = os.path.join(here, "..", "data", "domain_names.json")
    conn = sqlite3.connect(db)

    uniq, cnt = missing_by_db(conn)
    print("[回填] 当前空缺: "
          + ", ".join(f"{k} 唯一{len(v):,}/处{cnt[k]:,}"
                      for k, v in sorted(uniq.items())), flush=True)
    if not uniq:
        print("[回填] 无需处理")
        return

    # ---- 阶段0: 本地缓存, 重建库后可秒级回填 ----
    cache = {} if args.no_cache else load_cache(cache_path)
    if cache:
        need = {a for s in uniq.values() for a in s}
        hit = {a: n for a, n in cache.items() if a in need}
        if hit:
            r, a = write_back(conn, hit)
            print(f"[缓存] 命中 {len(hit):,} 个登录号, "
                  f"写回 {r:,} 行 / {a:,} 处", flush=True)
            uniq, cnt = missing_by_db(conn)
            if not uniq:
                print("[完成] 缓存已覆盖全部空缺")
                conn.close()
                return

    dbs = [d for d in DB_ALIAS if not args.only or d in args.only]
    grand_rows = grand_acc = 0

    for dbn in dbs:
        accs = uniq.get(dbn, set())
        if not accs:
            continue
        lib = DB_ALIAS[dbn]
        if len(accs) <= args.threshold:
            print(f"\n== {dbn} ({lib}) 唯一{len(accs):,} -> 逐条并发 ==",
                  flush=True)
            hit = fetch_individual(accs, lib=lib)
        elif dbn == "InterPro":
            # InterPro 无有效 member 列表接口, 直接逐条
            print(f"\n== InterPro 唯一{len(accs):,} -> 逐条并发 ==", flush=True)
            hit = fetch_individual(accs, lib="interpro")
        else:
            print(f"\n== {dbn} ({lib}) 唯一{len(accs):,} -> 分页全量 ==",
                  flush=True)
            got = fetch_library_names(lib, cap_pages=args.cap_pages)
            hit = {a: n for a, n in got.items() if a in accs}
            fb = 0                       # :SF 子家族回退父家族名
            for a in accs - set(hit):
                if ":" in a:
                    base = a.split(":", 1)[0].upper()
                    if base in got:
                        hit[a] = got[base]
                        fb += 1
            if fb:
                print(f"[{dbn}] 子家族回退父家族名 +{fb:,}", flush=True)
            print(f"[{dbn}] 命中 {len(hit):,}/{len(got):,}", flush=True)

        if hit:
            r, a = write_back(conn, hit)
            sync_names_table(conn, hit, dbn)
            grand_rows += r
            grand_acc += a
            cache.update(hit)
            if not args.no_cache:
                save_cache(cache_path, cache)
            print(f"[{dbn}] 已写回 {r:,} 行 / {a:,} 处 (缓存累计 "
                  f"{len(cache):,})", flush=True)

    _, cnt2 = missing_by_db(conn)
    for dbn, why in NO_API.items():
        if cnt2.get(dbn):
            print(f"[跳过] {dbn} 空 {cnt2[dbn]:,} 处 — {why}", flush=True)
    print(f"\n[完成] 本次更新 {grand_rows:,} 行 / 填充 {grand_acc:,} 处, "
          f"剩余空缺 {sum(cnt2.values()):,} 处", flush=True)
    conn.close()


if __name__ == "__main__":
    main()
