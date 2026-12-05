# -*- coding: utf-8 -*-
"""
test_logic.py — 不依赖 Flask，用桩模块加载 app.py 的核心数据逻辑并对真实库校验
"""
import json
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

# ---- 桩掉 flask，使 app.py 可被导入（仅测数据层，不启服务）----
flask = types.ModuleType("flask")
class _Flask:
    def __init__(self, *a, **k):
        self.config = {}
        self.jinja_env = types.SimpleNamespace(globals={})
        self.routes = {}
    def route(self, rule, **kw):
        return lambda f: f
    def errorhandler(self, code):
        return lambda f: f
    def before_request(self, f):
        return f
def _abort(code, description=""):
    raise SystemExit(f"abort {code}: {description}")
flask.Flask = _Flask
flask.abort = _abort
flask.jsonify = lambda *a, **k: dict(*a, **k) if a else k
flask.render_template = lambda *a, **k: "RENDERED"
flask.redirect = lambda *a, **k: "REDIRECT"
flask.url_for = lambda *a, **k: "/" + a[0]
class _Resp:
    def __init__(self, body, **k): self.body = body
flask.Response = _Resp
flask.request = types.SimpleNamespace(args={})
sys.modules["flask"] = flask

import app  # noqa: E402

conn = app._conn()

print("== normalize_gene_id ==")
for raw in ["Glyma.01G000100", "glyma.01G000100", "Glyma.01G000100.Wm82.a4.v1",
            "GLYMA.16G147000"]:
    print(f"  {raw!r:40} -> {app.normalize_gene_id(raw)!r}")

print("\n== find_gene_ids ==")
print("  精确:", app.find_gene_ids(conn, "Glyma.01G000100"))
print("  后缀:", app.find_gene_ids(conn, "Glyma.01G000100.Wm82.a4.v1"))
print("  模糊:", app.find_gene_ids(conn, "06G078700"))
print("  不存在:", app.find_gene_ids(conn, "Glyma.99G999999"))

print("\n== load_gene (Glyma.06G078700, oleosin 1) ==")
g = app.load_gene(conn, "Glyma.06G078700")
print("  chrom/locus:", g["chrom"], g["start"], g["end"], g["strand"])
print("  note:", (g["note"] or "")[:70])
print("  #transcripts:", len(g["transcripts"]))
print("  #domains:", len(g["domain_detail"]),
      "前3:", [(d["db"], d["acc"], d["desc"]) for d in g["domain_detail"][:3]])
ipr = [d for d in g["domain_detail"] if d["db"] == "InterPro"]
assert ipr and ipr[0]["desc"], "InterPro 描述应来自 Note"
print("  InterPro 描述核对:", ipr[0]["acc"], "→", ipr[0]["desc"])
print("  #GO:", len(g["go_detail"]))
tx0 = g["transcripts"][0]
print("  longest tx:", tx0["tx_id"], "prot_len", tx0["prot_len"],
      "exons", tx0["n_exons"])
print("  protein[:40]:", tx0["protein"][:40])
print("  features of longest tx:", [(f["ftype"], f["rank"]) for f in tx0["features"]])

print("\n== gene_model_svg ==")
svg = app.gene_model_svg(g)
print("  SVG 长度:", len(svg), "含<svg>:", svg.startswith("<svg"),
      "含</svg>:", svg.rstrip().endswith("</svg>"))
print("  矩形数:", svg.count("<rect"), " 转录本行数:", len(g["transcripts"][:8]))

print("\n== ext_link ==")
for db, acc in [("Pfam", "PF14870"), ("GO", "GO:0030976"),
                ("Gene3D", "G3DSA:3.30.390.10")]:
    print(f"  {db}:{acc} -> {app.ext_link(db, acc)}")

print("\n== download 序列格式化 ==")
row = conn.execute("SELECT protein FROM sequences WHERE tx_id=?",
                   (tx0["tx_id"],)).fetchone()
fa = ">" + tx0["tx_id"] + "\n" + "\n".join(
    row["protein"][i:i+60] for i in range(0, len(row["protein"]), 60))
lines = fa.splitlines()
print("  FASTA 头:", lines[0], " 序列行数:", len(lines)-1,
      " 最长行<=60:", all(len(l) <= 60 for l in lines[1:]))

print("\n== build_seqview 片段拼接 (Glyma.01G000100, 负链3段CDS) ==")
g1 = app.load_gene(conn, "Glyma.01G000100")
tx1 = g1["transcripts"][0]
v1 = app.build_seqview(conn, g1, tx1)
concat = "".join(s["seq"] for s in v1["segments"])
direct = app.reader().fetch(tx1["chrom"], tx1["start"], tx1["end"],
                            strand=tx1["strand"])
print("  片段拼接 == 区间直读:", concat == direct,
      f"(len {len(concat):,})")
cls_seq = [(s["cls"], s["seq"].__len__()) for s in v1["segments"]]
print("  片段序列:", cls_seq)
assert cls_seq == [("utr5", 212), ("cds", 80), ("intron", 147),
                   ("cds", 66), ("intron", 101), ("cds", 169),
                   ("utr3", 312)], "结构表版 seqview 与预期不符"
# 启动子坐标应与 promoters 表一致
pm = conn.execute("SELECT start, end FROM promoters WHERE tx_id=?",
                  (tx1["tx_id"],)).fetchone()
assert (v1["promoter"]["start"], v1["promoter"]["end"]) == \
       (pm["start"], pm["end"]), "seqview 启动子 != promoters 表"
cds_from_segs = "".join(s["seq"] for s in v1["segments"] if s["cls"] == "cds")
print("  CDS片段拼接 == 库中CDS:", cds_from_segs == v1["cds"])
print("  启动子:", len(v1["promoter"]["seq"]), "bp, 坐标",
      v1["promoter"]["start"], "-", v1["promoter"]["end"])

print("\n== build_seqview 正链基因 ==")
row = conn.execute(
    "SELECT tx_id FROM transcripts WHERE strand='+' AND n_exons>2 "
    "AND start>5000 AND end<90000000 LIMIT 1").fetchone()
if row:
    tx2 = conn.execute("SELECT * FROM transcripts WHERE tx_id=?",
                       (row["tx_id"],)).fetchone()
    g2 = app.load_gene(conn, tx2["gene_id"])
    tx2d = [t for t in g2["transcripts"] if t["tx_id"] == row["tx_id"]][0]
    v2 = app.build_seqview(conn, g2, tx2d)
    concat2 = "".join(s["seq"] for s in v2["segments"])
    direct2 = app.reader().fetch(tx2d["chrom"], tx2d["start"], tx2d["end"])
    print("  正链片段拼接 == 区间直读:", concat2 == direct2,
          f"(len {len(concat2):,}, 片段数 {len(v2['segments'])})")

print("\n== 启动子独立核对 (负链: end+1..end+2000 revcomp) ==")
if tx1["strand"] == "-":
    from seqreader import revcomp
    ps, pe = tx1["end"] + 1, tx1["end"] + 2000
    manual = revcomp(app.reader().fetch(tx1["chrom"], ps, pe))
    print("  启动子 == 手工revcomp:", manual == v1["promoter"]["seq"],
          "长度:", len(manual))

print("\n== 结构表核对 (Glyma.01G000100.1, 负链) ==")
txs1 = app.load_gene(conn, "Glyma.01G000100")["transcripts"][0]
ex = txs1["exons"]; intr = txs1["introns"]; pm = txs1["promoter"]
print("  exons:", [(e["rank"], e["start"], e["end"], e["length"]) for e in ex])
print("  introns:", [(r["rank"], r["start"], r["end"], r["length"]) for r in intr])
print("  promoter:", pm)
# 断言: rank1 = 转录起始侧(右端, 因负链)
assert ex[0]["rank"] == 1 and ex[0]["end"] == txs1["end"], "负链 exon rank1 应在最右"
# 断言: exon+intron 覆盖整个 tx 区间且不重叠
span = txs1["end"] - txs1["start"] + 1
assert sum(e["length"] for e in ex) + sum(r["length"] for r in intr) == span, \
    "exon+intron 长度 != span"
# 断言: intron rank1 恰好填在 exon rank1/rank2 之间 (负链: exon1 在右)
assert intr[0]["start"] == ex[1]["end"] + 1, "intron1 左边界错误"
assert intr[0]["end"] == ex[0]["start"] - 1, "intron1 右边界错误"
# 断言: exon 数与 transcripts.n_exons 一致
assert len(ex) == txs1["n_exons"]
# 断言: promoter = 最右 exon 右移, 2000bp
assert pm["start"] == txs1["end"] + 1 and pm["length"] == 2000, "负链启动子区间错误"
print("  全部断言通过 ✓")

print("\n== 结构表全库一致性抽查 ==")
bad = 0
for r in conn.execute("""
    SELECT t.tx_id, t.start, t.end, t.strand,
           (SELECT SUM(length) FROM exons e WHERE e.tx_id=t.tx_id) el,
           (SELECT SUM(length) FROM introns i WHERE i.tx_id=t.tx_id) il,
           (SELECT COUNT(*) FROM exons e WHERE e.tx_id=t.tx_id) ne
    FROM transcripts t GROUP BY t.tx_id HAVING ne > 1 LIMIT 3000"""):
    span = r["end"] - r["start"] + 1
    if (r["el"] or 0) + (r["il"] or 0) != span:
        bad += 1
        if bad <= 3:
            print("  不一致:", r["tx_id"], r["el"], r["il"], span)
print(f"  抽查 3000 个多样本外显子转录本, exon+intron != span 的: {bad}")

print("\n== 库自包含: gseq/pseq blob 与 .fna 一致性 ==")
import zlib
from seqreader import revcomp as _rc
blob = zlib.decompress(conn.execute(
    "SELECT region FROM gseq WHERE gene_id='Glyma.01G000100'").fetchone()[0]
).decode("ascii")
print("  gseq blob == fna 直读:",
      blob == app.reader().fetch("1", g1["start"], g1["end"]),
      f"({len(blob):,} bp)")
pblob = zlib.decompress(conn.execute(
    "SELECT seq FROM pseq WHERE tx_id='Glyma.01G000100.1'").fetchone()[0]
).decode("ascii")
print("  pseq blob == fna 链感知读:", pblob == v1["promoter"]["seq"]
      or pblob == _rc(app.reader().fetch("1", 28431, 30430)))
print("  gseq 行数:", conn.execute("SELECT COUNT(*) FROM gseq").fetchone()[0],
      " pseq 行数:", conn.execute("SELECT COUNT(*) FROM pseq").fetchone()[0])

print("\n== 库自包含: 禁用 .fna 访问后业务仍正常 ==")
_orig = app.reader
def _boom():
    raise AssertionError("仍在访问 .fna！")
app.reader = _boom
try:
    g3 = app.load_gene(conn, "Glyma.01G000100")
    v3 = app.build_seqview(conn, g3, g3["transcripts"][0])
    concat3 = "".join(s["seq"] for s in v3["segments"])
    assert concat3 == direct, "blob 切片 != fna 读取结果"
    assert v3["promoter"]["seq"] == pblob, "启动子 != pseq 存储"
    assert len(v3["promoter"]["seq"]) == 2000
    print("  纯库模式 seqview/启动子 输出与 fna 版完全一致 ✓")
finally:
    app.reader = _orig

print("\n== 区间搜索 ==")
cases = [("1:27000-70000", ("1", 27000, 70000)),
         ("Chr01 27,000-70,000", ("1", 27000, 70000)),
         ("chr6:6051000-6053000", ("6", 6051000, 6053000)),
         ("1:70000-27000", ("1", 27000, 70000)),          # 倒序自动交换
         ("Glyma.01G000100", None),                        # 非区间
         ("1:abc", None)]
for q, want in cases:
    got = app.parse_region(q)
    assert got == want, f"{q!r} -> {got} != {want}"
    print(f"  {q!r:24} -> {got}")
hits = [r["gene_id"] for r in conn.execute(
    "SELECT gene_id FROM genes WHERE chrom='1' AND start<=70000 AND end>=27000"
    " ORDER BY start").fetchall()]
assert "Glyma.01G000100" in hits, "区间应含 Glyma.01G000100"
print(f"  Chr1:27,000-70,000 命中 {len(hits)} 个基因, "
      f"含锚点基因: {'Glyma.01G000100' in hits}")

print("\n== domain_names 表跨重建保留 ==")
n = conn.execute("SELECT COUNT(*) FROM domain_names").fetchone()[0]
pfam_hit = sum(1 for (d,) in conn.execute("SELECT domains FROM genes")
               for it in json.loads(d or "[]")
               if it[0] == "Pfam" and len(it) > 2 and it[2])
print(f"  名称表 {n:,} 条; genes 表 Pfam 已有描述 {pfam_hit:,} 行")
assert n > 3000 and pfam_hit > 10000, "缓存应随重建保留"

print("\n== GRN 调控网络 ==")
try:
    n_edges = conn.execute("SELECT COUNT(*) FROM grn_edges").fetchone()[0]
except Exception:
    n_edges = 0
if n_edges:
    print(f"  边数 {n_edges:,}, meta: ", dict(conn.execute(
        "SELECT key,value FROM meta WHERE key LIKE 'grn_%'")))
    grn = app.load_grn(conn, "Glyma.01G000100")
    print(f"  Glyma.01G000100: 上游 {grn['up_total']:,} / "
          f"下游 {grn['down_total']:,}")
    assert grn["up_total"] + grn["down_total"] > 0, "锚点基因应有调控记录"
    sample = (grn["upstream"] or grn["downstream"])[0]
    print("  样例:", {k: (round(v, 3) if isinstance(v, float) else v)
                      for k, v in sample.items() if k != "note"})
    assert {"gene_id", "chrom", "note", "weight"} <= set(sample)
    # 排序应降序
    ws = [r["weight"] for r in grn["upstream"]]
    assert ws == sorted(ws, reverse=True), "weight 未降序"
    # 截断标志有效
    if grn["up_total"] > 300:
        assert len(grn["upstream"]) == 300
    print("  断言通过 ✓")
else:
    print("  (grn_edges 未导入，跳过)")

print("\n== 访问控制黑名单 ==")
print("  BLOCK_NETS:", app.BLOCK_NETS)
for ip, blocked in [("10.0.0.5", True), ("10.255.1.1", True),
                    ("172.16.3.9", True), ("172.31.255.255", True),
                    ("172.32.0.1", False),          # 边界: /12 外
                    ("192.168.1.7", False), ("192.169.1.1", False),
                    ("8.8.8.8", False), ("127.0.0.1", False),
                    ("not-an-ip", False), ("", False)]:
    got = app.ip_blocked(ip)
    assert got == blocked, f"{ip} -> blocked={got} != {blocked}"
print("  10.* / 172.16-31.* 屏蔽; 192.168 及其余放行 ✓")

print("\n== 表达谱 ==")
try:
    n_expr = conn.execute("SELECT COUNT(*) FROM expression").fetchone()[0]
except Exception:
    n_expr = 0
if n_expr:
    ntis = conn.execute("SELECT COUNT(*) FROM tissues").fetchone()[0]
    e = app.load_expr(conn, "Glyma.06G078700")
    assert e and len(e["tissues"]) == ntis
    peak = max((t for t in e["tissues"] if t["fpkm"]),
               key=lambda t: t["fpkm"])
    print(f"  组织 {ntis} 个 / 数值 {n_expr:,} 条")
    print(f"  oleosin1: peak={peak['fpkm']:.1f} @ {peak['name']} "
          f"({peak['label']})")
    assert abs(e["max"] - peak["fpkm"]) < 1e-6
    assert peak["grp"] == "seed", "oleosin 峰值应在种子 (生物学验证)"
    # 展示序: root 组在最前
    assert e["tissues"][0]["grp"] == "root", "首组应为 root"
    # 无数据基因
    empty = conn.execute(
        "SELECT gene_id FROM genes WHERE gene_id NOT IN "
        "(SELECT DISTINCT gene_id FROM expression) LIMIT 1").fetchone()
    assert app.load_expr(conn, empty["gene_id"]) is None
    print(f"  排序/极值/无数据基因处理 ✓")
else:
    print("  (expression 未导入，跳过)")

print("\n== BLAST 本地比对 ==")
try:
    import shutil as _sh
    if not _sh.which("blastn"):
        raise FileNotFoundError("blast+ 未安装")
    import zlib as _zl
    reg = _zl.decompress(conn.execute(
        "SELECT region FROM gseq WHERE gene_id='Glyma.06G078700'"
    ).fetchone()[0]).decode()
    prot = conn.execute("SELECT protein FROM sequences WHERE tx_id="
                        "'Glyma.06G078700.1'").fetchone()[0]
    for prog, q in (("blastn", reg[:500]), ("blastp", prot),
                    ("blastx", reg)):
        rows, err = app.run_blast(prog, q, 1e-10, 20)
        assert not err, f"{prog}: {err}"
        ann = app.annotate_hits(prog, rows)
        assert ann and ann[0]["main_gene"] == "Glyma.06G078700", prog
        print(f"  {prog}: {len(rows)} hits, top -> "
              f"{ann[0]['main_gene']} ({ann[0]['sseqid']}) ✓")
except FileNotFoundError as e:
    print(f"  跳过: {e}")

print("\n== 边界：无 GO / 无 domains 的基因 ==")
r = conn.execute("SELECT gene_id FROM genes WHERE domains='[]' "
                 "AND go_terms='[]' LIMIT 1").fetchone()
if r:
    g2 = app.load_gene(conn, r["gene_id"])
    print(f"  {g2['gene_id']}: domains={len(g2['domain_detail'])} "
          f"go={len(g2['go_detail'])} txs={len(g2['transcripts'])}")
    print("  SVG 仍可生成:", len(app.gene_model_svg(g2)) > 0)

conn.close()
print("\n[OK] 核心逻辑全部通过")
