# -*- coding: utf-8 -*-
"""
build_blast_dbs.py — 构建本站 BLAST 用的本地数据库

产出 (data/blast/):
    nt.*   核酸库  <- Genome/soybean.fna
    nr.faa / nr.*  蛋白库 <- sqlite sequences 中各基因最长转录本蛋白

用法: python3 scripts/build_blast_dbs.py [--rebuild-nt] [--rebuild-nr]
依赖: blast+ (blastn/blastp/makeblastdb)
"""

import argparse
import os
import shutil
import sqlite3
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
GENOME = os.path.abspath(os.path.join(PROJ, "..", "Genome", "soybean.fna"))
DB = os.path.join(PROJ, "data", "soybean.db")
OUT = os.path.join(PROJ, "data", "blast")


def run(cmd):
    print("[blast-db] $ " + " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    for line in (r.stdout + r.stderr).splitlines():
        if line.strip():
            print("   ", line.strip(), flush=True)
    if r.returncode != 0:
        sys.exit(f"[错误] 命令失败 (rc={r.returncode}): {cmd[0]}")
    return r


def exists_base(prefix):
    return os.path.isfile(prefix + ".nin") or os.path.isfile(prefix + ".pin")


def build_nt(force):
    if exists_base(os.path.join(OUT, "nt")) and not force:
        print("[nt] 已存在，跳过（--rebuild-nt 强制重建）", flush=True)
        return
    if not os.path.isfile(GENOME):
        sys.exit(f"[错误] 基因组不存在: {GENOME}")
    t0 = time.time()
    print(f"[nt] makeblastdb {GENOME} -> blast/nt (约数分钟)", flush=True)
    run(["makeblastdb", "-in", GENOME, "-dbtype", "nucl",
         "-out", os.path.join(OUT, "nt"),
         "-title", "Glycine max Wm82.a4.v1 genome"])
    print(f"[nt] 完成, 用时 {time.time()-t0:.0f}s", flush=True)


def dump_proteins(faa_path):
    conn = sqlite3.connect(DB)
    cur = conn.execute("""
        SELECT s.tx_id, s.protein FROM sequences s
        JOIN transcripts t ON t.tx_id = s.tx_id
        WHERE s.protein != '' AND t.longest = 1
          AND t.tx_id = (SELECT MIN(t2.tx_id) FROM transcripts t2
                         WHERE t2.gene_id = t.gene_id AND t2.longest = 1)
    """)
    n = 0
    with open(faa_path, "w", encoding="utf-8") as fh:
        for tx_id, prot in cur:
            gid = tx_id.rsplit(".", 1)[0]
            note = conn.execute(
                "SELECT substr(note,1,120) FROM genes WHERE gene_id=?",
                (gid,)).fetchone()
            desc = (note[0] if note and note[0] else "hypothetical protein")
            desc = desc.replace("\n", " ")
            fh.write(f">{tx_id} {desc}\n")
            for i in range(0, len(prot), 60):
                fh.write(prot[i:i + 60] + "\n")
            n += 1
    conn.close()
    print(f"[nr] 导出最长转录本蛋白 {n:,} 条 -> {faa_path}", flush=True)
    return n


def build_nr(force):
    if exists_base(os.path.join(OUT, "nr")) and not force:
        print("[nr] 已存在，跳过（--rebuild-nr 强制重建）", flush=True)
        return
    faa = os.path.join(OUT, "nr.faa")
    if not os.path.isfile(faa) or force:
        dump_proteins(faa)
    run(["makeblastdb", "-in", faa, "-dbtype", "prot",
         "-out", os.path.join(OUT, "nr"),
         "-title", "Glycine max Wm82.a4.v1 proteins",
         "-parse_seqids"])
    print("[nr] 完成", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild-nt", action="store_true")
    ap.add_argument("--rebuild-nr", action="store_true")
    args = ap.parse_args()

    if not shutil.which("makeblastdb"):
        sys.exit("[错误] 未找到 blast+ 程序 (makeblastdb)，请先安装")
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    build_nt(args.rebuild_nt)
    build_nr(args.rebuild_nr)
    print(f"\n[完成] BLAST 库就绪 {OUT}, 总用时 {time.time()-t0:.0f}s",
          flush=True)


if __name__ == "__main__":
    main()
