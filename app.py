# -*- coding: utf-8 -*-
"""
app.py — 大豆基因组数据网站 (Phytozome 风格) 的 Flask 后端

启动:
    pip install flask            # 需先安装依赖
    python3 app.py               # 默认 http://127.0.0.1:5050

路由:
    /                        首页 / 基因搜索
    /search?q=...            搜索 (支持 Glyma.01G000100, 01G000100, 带版本后缀)
    /gene/<gene_id>          基因报告页 (Phytozome 风格)
    /api/gene/<gene_id>      基因数据 JSON (供程序调用/后期扩展)
    /api/region              区间查询 ?chrom=1&start=27000&end=70000
    /download/tx/<tx_id>/<cds|protein>.fa      转录本序列下载
    /download/gene/<gene_id>/genomic.fa        基因区间基因组序列
"""

import ipaddress
import json
import os
import sqlite3
import zlib
from urllib.parse import unquote_plus

from flask import (Flask, abort, jsonify, render_template, request,
                   redirect, url_for, Response)

from seqreader import GenomeReader, revcomp

HERE = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.environ.get("SOYDB", os.path.join(HERE, "data", "soybean.db"))
FASTA_PATH = os.environ.get("SOYFA", os.path.abspath(
    os.path.join(HERE, "..", "Genome", "soybean.fna")))

# 访问控制（黑名单）：默认屏蔽 10.x 与 172.16-31.x 段，其余照常访问；
# 本机回环始终放行。可用环境变量覆盖：
#   SOY_BLOCK="10.0.0.0/8,172.16.0.0/12"
BLOCK_NETS = [ipaddress.ip_network(n.strip()) for n in
              os.environ.get("SOY_BLOCK", "10.0.0.0/8,172.16.0.0/12")
              .split(",") if n.strip()]


def ip_blocked(ip: str) -> bool:
    try:
        addr = ipaddress.ip_address(ip)
    except ValueError:
        return False
    if addr.is_loopback:
        return False
    return any(addr in net for net in BLOCK_NETS)


app = Flask(__name__)
app.config["TEMPLATES_AUTO_RELOAD"] = True


@app.before_request
def restrict_network():
    if ip_blocked(request.remote_addr or ""):
        print(f"[访问控制][拒绝] {request.remote_addr} -> "
              f"{request.path}", flush=True)
        abort(403, description="该网段被禁止访问本服务")

# ---------------------------------------------------------------- 数据访问

def _conn():
    if not os.path.isfile(DB_PATH):
        abort(503, description="数据库尚未生成，请先运行 scripts/build_db.py")
    conn = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


_reader = None


def reader():
    global _reader
    if _reader is None:
        conn = _conn()
        _reader = GenomeReader(conn, FASTA_PATH)
        conn.close()
    return _reader


def normalize_gene_id(raw: str) -> str:
    """去掉版本后缀 / 大小写容错: Glyma.01G000100.Wm82.a4.v1 -> Glyma.01G000100"""
    gid = raw.strip()
    for suf in (".Wm82.a4.v1", ".wma4v1", ".v1"):
        if gid.endswith(suf):
            gid = gid[: -len(suf)]
    if gid.upper().startswith("GLYMA."):
        gid = "Glyma." + gid[6:]
    return gid


def find_gene_ids(conn, q: str):
    """精确 -> 去后缀 -> 模糊 三级匹配，返回列表。"""
    gid = normalize_gene_id(q)
    row = conn.execute("SELECT gene_id FROM genes WHERE gene_id = ?",
                       (gid,)).fetchone()
    if row:
        return [row["gene_id"]]
    rows = conn.execute(
        "SELECT gene_id FROM genes WHERE gene_id LIKE ? LIMIT 51",
        (f"%{gid}%",)).fetchall()
    return [r["gene_id"] for r in rows]


# ---------------------------------------------------------------- 外部链接

def ext_link(db: str, acc: str) -> str:
    table = {
        "Pfam":     f"https://www.ebi.ac.uk/interpro/entry/pfam/{acc}",
        "InterPro": f"https://www.ebi.ac.uk/interpro/entry/interpro/{acc}",
        "PANTHER":  f"https://www.pantherdb.org/search/searchById.jsp?searchText={acc}",
        "Gene3D":   f"https://www.cathdb.info/version/latest/superfamily/{acc.split(':', 1)[-1]}",
        "Superfamily": f"https://supfam.org/SUPERFAMILY/cgi-bin/scop.cgi?ipid={acc}",
        "SMART":    f"https://smart.embl.de/smart/show_motif.pl?smartid={acc}",
        "Prosite":  f"https://www.expasy.org/prosite/{acc}",
        "GO":       f"https://www.ebi.ac.uk/QuickGO/term/{acc}",
    }
    return table.get(db, f"https://www.ebi.ac.uk/interpro/?q={acc}")


def phytozome_url(gene_id: str) -> str:
    return (f"https://phytozome-next.jgi.doe.gov/report/gene/"
            f"Gmax_wm82.a4.v1/{gene_id}")


# ---------------------------------------------------------------- 组装数据

def load_gene(conn, gene_id: str):
    g = conn.execute("SELECT * FROM genes WHERE gene_id = ?",
                     (gene_id,)).fetchone()
    if g is None:
        return None
    gene = dict(g)
    gene["domains"] = json.loads(gene["domains"] or "[]")
    gene["go_terms"] = json.loads(gene["go_terms"] or "[]")

    txs = []
    for t in conn.execute(
            "SELECT * FROM transcripts WHERE gene_id = ? "
            "ORDER BY longest DESC, tx_id", (gene_id,)):
        tx = dict(t)
        tx["domains"] = json.loads(tx["domains"] or "[]")
        tx["go_terms"] = json.loads(tx["go_terms"] or "[]")
        feats = conn.execute(
            "SELECT * FROM features WHERE tx_id = ? ORDER BY rank",
            (tx["tx_id"],)).fetchall()
        tx["features"] = [dict(f) for f in feats]
        _attach_structure(conn, tx)
        txs.append(tx)
    gene["transcripts"] = txs

    seqs = {r["tx_id"]: (r["cds"], r["protein"]) for r in conn.execute(
        "SELECT tx_id, cds, protein FROM sequences WHERE tx_id IN ({})".format(
            ",".join("?" * len(txs))), [t["tx_id"] for t in txs])} if txs else {}
    for tx in txs:
        cds, prot = seqs.get(tx["tx_id"], ("", ""))
        tx["protein"] = prot or ""
        tx["cds"] = cds or ""
        tx["protein_preview"] = (prot[:60] + "...") if len(prot) > 60 else prot

    # 合并所有转录本的 GO / 结构域，附登录号名称(取自 gene note)
    note_names = _names_from_note(gene.get("note") or "")
    gene["go_detail"] = [{"acc": go, "name": note_names.get(go, ""),
                          "link": ext_link("GO", go)}
                         for go in sorted(set(gene["go_terms"]))]
    # domains JSON: [[db, acc, desc], ...] (兼容旧的两元素格式)
    dom = {}
    for src in [gene["domains"]] + [tx["domains"] for tx in txs]:
        for d in src:
            db, acc = d[0], d[1]
            desc = d[2] if len(d) > 2 else ""
            cur_desc = dom.setdefault(db, {}).get(acc, "")
            if desc and (not cur_desc or len(desc) > len(cur_desc)):
                dom[db][acc] = desc
    gene["domain_detail"] = [
        {"db": db, "acc": acc, "desc": desc, "link": ext_link(db, acc)}
        for db, accs in sorted(dom.items())
        for acc, desc in sorted(accs.items())]
    return gene


def _names_from_note(note: str) -> dict:
    """从 Note 里抽取 'GO:0030976 (thiamine ...)' 形式的名称。"""
    import re
    return {m[0]: m[1] for m in re.findall(
        r"(GO:\d{7})\s*\(([^)]+)\)", note or "")}


def _attach_structure(conn, tx) -> None:
    """从 exons/introns/promoters 表读取固化结构 (旧库无表时跳过)。"""
    try:
        tx["exons"] = [dict(r) for r in conn.execute(
            "SELECT rank, start, end, length FROM exons "
            "WHERE tx_id = ? ORDER BY rank", (tx["tx_id"],))]
        tx["introns"] = [dict(r) for r in conn.execute(
            "SELECT rank, start, end, length FROM introns "
            "WHERE tx_id = ? ORDER BY rank", (tx["tx_id"],))]
        p = conn.execute("SELECT chrom, strand, start, end, length "
                         "FROM promoters WHERE tx_id = ?",
                         (tx["tx_id"],)).fetchone()
        tx["promoter"] = dict(p) if p else None
    except sqlite3.OperationalError:
        print(f"[app][警告] 结构表缺失，请用新版 build_db.py 重建数据库",
              flush=True)
        tx["exons"] = tx["introns"] = None
        tx["promoter"] = None


# ---------------------------------------------------------------- 序列视图
PROMOTER_LEN = 2000
CLS_MAP = {"CDS": "cds", "five_prime_UTR": "utr5", "three_prime_UTR": "utr3"}


def _chrom_len(conn, chrom) -> int:
    r = conn.execute("SELECT length FROM chroms WHERE seqid = ?",
                     (chrom,)).fetchone()
    return r[0] if r else 0


# ---- 序列本体: 优先取库内压缩 blob, 旧库无 blob 时回退 .fna ----

def gene_region(conn, gene) -> str:
    """基因全区间的正链序列 (来自 gseq 表)。"""
    r = conn.execute("SELECT region FROM gseq WHERE gene_id = ?",
                     (gene["gene_id"],)).fetchone()
    if r is not None:
        return zlib.decompress(r["region"]).decode("ascii")
    print(f"[app][警告] gseq 无 {gene['gene_id']}，回退读取 .fna；"
          f"建议用新版 build_db.py 重建", flush=True)
    return reader().fetch(gene["chrom"], gene["start"], gene["end"])


def slice_region(region: str, gstart: int, s: int, e: int, strand: str) -> str:
    """从基因区间切出 [s,e]（基因组坐标）；负链取反向互补。"""
    sub = region[s - gstart: e - gstart + 1]
    return revcomp(sub) if strand == "-" else sub


def tx_promoter_seq(conn, tx_id) -> str:
    r = conn.execute("SELECT seq FROM pseq WHERE tx_id = ?",
                     (tx_id,)).fetchone()
    if r is not None:
        return zlib.decompress(r["seq"]).decode("ascii")
    p = conn.execute("SELECT chrom, strand, start, end FROM promoters "
                     "WHERE tx_id = ?", (tx_id,)).fetchone()
    if p:                       # 旧库兜底：按坐标现读 .fna
        return reader().fetch(p["chrom"], p["start"], p["end"],
                              strand=p["strand"])
    return ""


def get_tx(conn, gene_id: str, tx_id: str | None):
    """选取转录本：指定 tx_id，否则最长。"""
    if tx_id:
        tx = conn.execute("SELECT * FROM transcripts WHERE tx_id = ? "
                          "AND gene_id = ?", (tx_id, gene_id)).fetchone()
        if tx is None:
            abort(404, description=f"转录本 {tx_id} 不属于基因 {gene_id}")
    else:
        tx = conn.execute(
            "SELECT * FROM transcripts WHERE gene_id = ? "
            "ORDER BY longest DESC, tx_id LIMIT 1", (gene_id,)).fetchone()
    return dict(tx) if tx else None


def build_seqview(conn, gene, tx) -> dict:
    """序列视图：片段坐标全部取自结构表 (features/exons/introns/promoters)，
    不再查询时推算；序列本体经字节索引从 FASTA 随机读取。"""
    chrom, strand = gene["chrom"], tx["strand"]
    ts, te = tx["start"], tx["end"]
    region = gene_region(conn, gene)          # 序列本体来自库内 blob
    gs = gene["start"]

    feats = [dict(f) for f in conn.execute(
        "SELECT ftype, start, end, rank FROM features WHERE tx_id = ? "
        "ORDER BY rank", (tx["tx_id"],))]
    exons = [dict(r) for r in conn.execute(
        "SELECT rank, start, end FROM exons WHERE tx_id = ? ORDER BY rank",
        (tx["tx_id"],))]
    if feats and not exons:
        raise RuntimeError("exons 表为空——请用新版 build_db.py 重建数据库")
    introns = {r["rank"]: (r["start"], r["end"]) for r in conn.execute(
        "SELECT rank, start, end FROM introns WHERE tx_id = ?",
        (tx["tx_id"],))}

    def fetch(s, e):
        return slice_region(region, gs, s, e, strand)

    # features 与 exons 均按转录方向 rank 有序；逐外显子吞掉归属其特征
    segs, fp = [], 0
    for ex in exons:
        lo = min(ex["start"], ex["end"])
        hi = max(ex["start"], ex["end"])
        while fp < len(feats) and lo <= feats[fp]["start"] <= hi:
            f = feats[fp]
            segs.append({"cls": CLS_MAP.get(f["ftype"], "cds"),
                         "start": f["start"], "end": f["end"],
                         "seq": fetch(f["start"], f["end"])})
            fp += 1
        gap = introns.get(ex["rank"])
        if gap:
            i_lo, i_hi = gap
            segs.append({"cls": "intron", "start": i_lo, "end": i_hi,
                         "seq": fetch(i_lo, i_hi)})
    if fp != len(feats):
        # 理论上不应发生：说明结构表与 features 不一致
        print(f"[app][警告] {tx['tx_id']}: {len(feats) - fp} 个特征未落入 "
              f"exon 区间，可能结构表过期", flush=True)

    p = conn.execute("SELECT start, end FROM promoters WHERE tx_id = ?",
                     (tx["tx_id"],)).fetchone()
    if p:
        prom = {"seq": tx_promoter_seq(conn, tx["tx_id"]),
                "start": p["start"], "end": p["end"],
                "requested": PROMOTER_LEN}
    else:
        prom = {"seq": "", "start": 0, "end": 0, "requested": 0}

    sq = conn.execute("SELECT cds, protein FROM sequences WHERE tx_id = ?",
                      (tx["tx_id"],)).fetchone()
    return {
        "gene_id": gene["gene_id"], "tx_id": tx["tx_id"],
        "chrom": chrom, "strand": strand,
        "span": [ts, te], "span_len": te - ts + 1,
        "promoter": prom,
        "segments": segs,
        "cds": (sq["cds"] if sq else "") or "",
        "protein": (sq["protein"] if sq else "") or "",
    }


GRN_LIMIT = 300          # 每个方向最多显示条数


def load_grn(conn, gene_id: str):
    """调控网络：上游 TF 与下游靶基因，均联表带出注释/位置。"""
    def q(other_col, where_col):
        try:
            return [dict(r) for r in conn.execute(
                f"""SELECT e.{other_col} AS gene_id, g.chrom, g.start,
                           g.end, g.strand, substr(g.note,1,120) AS note,
                           e.genie3, e.pcc, e.atdap, e.soydap, e.weight
                    FROM grn_edges e
                    LEFT JOIN genes g ON g.gene_id = e.{other_col}
                    WHERE e.{where_col} = ?
                    ORDER BY e.weight DESC LIMIT ?""",
                (gene_id, GRN_LIMIT + 1)).fetchall()]
        except sqlite3.OperationalError:      # grn_edges 未导入
            return []
    up = q("tf", "target")
    down = q("target", "tf")
    return {"upstream": up[:GRN_LIMIT], "up_total": len(up),
            "downstream": down[:GRN_LIMIT], "down_total": len(down)}


def gene_model_svg(gene) -> str:
    """服务端绘制基因结构图 (SVG)，Phytozome Report 风格。"""
    W, row_h, top = 1000, 34, 30
    txs = gene["transcripts"][:8]          # 最多画 8 条转录本
    if not txs:
        return ""
    g_start, g_end = gene["start"], gene["end"]
    span = max(g_end - g_start, 1)
    pad = 40

    def x(pos):
        return pad + (pos - g_start) / span * (W - 2 * pad)

    H = top + row_h * len(txs) + 60
    parts = [f'<svg viewBox="0 0 {W} {H}" xmlns="http://www.w3.org/2000/svg" '
             f'font-family="Segoe UI,Arial,sans-serif" font-size="11">',
             f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>']
    # 染色体刻度
    y_axis = top + row_h * len(txs) + 14
    parts.append(f'<line x1="{pad}" y1="{y_axis}" x2="{W-pad}" y2="{y_axis}" '
                 f'stroke="#666" stroke-width="1"/>')
    for i in range(5):
        pos = g_start + span * i // 4
        parts.append(f'<line x1="{x(pos):.0f}" y1="{y_axis-4}" '
                     f'x2="{x(pos):.0f}" y2="{y_axis+4}" stroke="#666"/>'
                     f'<text x="{x(pos):.0f}" y="{y_axis+18}" '
                     f'text-anchor="middle" fill="#444">{pos:,}</text>')
    parts.append(f'<text x="{W/2:.0f}" y="{H-6}" text-anchor="middle" '
                 f'fill="#444">Chr{gene["chrom"]} ({gene["strand"]} strand, '
                 f'{span:,} bp)</text>')

    for i, tx in enumerate(txs):
        y = top + i * row_h + 12
        label = tx["tx_id"] + (" (longest)" if tx["longest"] else "")
        parts.append(f'<text x="4" y="{y+4}" fill="#20544f">{label}</text>')
        parts.append(f'<line x1="{x(tx["start"]):.1f}" y1="{y}" '
                     f'x2="{x(tx["end"]):.1f}" y2="{y}" stroke="#9db8b5"/>')
        for f in tx["features"]:
            fx1, fx2 = x(f["start"]), x(f["end"])
            wd = max(fx2 - fx1, 1.5)
            if f["ftype"] == "CDS":
                parts.append(f'<rect x="{fx1:.1f}" y="{y-6:.1f}" width="{wd:.1f}" '
                             f'height="12" fill="#20544f" stroke="#143a36"/>')
            else:
                parts.append(f'<rect x="{fx1:.1f}" y="{y-3:.1f}" width="{wd:.1f}" '
                             f'height="6" fill="#7aa6a1" stroke="#5f8c87"/>')
    # 图例
    ly = 8
    parts.append(f'<rect x="{W-270}" y="{ly-6}" width="14" height="9" '
                 f'fill="#20544f"/><text x="{W-252}" y="{ly+2}">CDS</text>'
                 f'<rect x="{W-210}" y="{ly-5}" width="14" height="7" '
                 f'fill="#7aa6a1"/><text x="{W-192}" y="{ly+2}">UTR</text>'
                 f'<line x1="{W-150}" y1="{ly-1}" x2="{W-120}" y2="{ly-1}" '
                 f'stroke="#9db8b5"/><text x="{W-114}" y="{ly+2}">intron</text>')
    parts.append("</svg>")
    return "".join(parts)


# ---------------------------------------------------------------- 路由

@app.route("/")
def index():
    conn = _conn()
    meta = {r[0]: r[1] for r in conn.execute("SELECT key, value FROM meta")}
    n_genes = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
    conn.close()
    return render_template("index.html", n_genes=n_genes, meta=meta)


import re as _re
_NUM = r"\d[\d,]*"
# chr1:27000-70000 | chr1 27000 70000 | 1:27,000-70,000 | scaffold_12:...
_REGION_RE = _re.compile(
    rf"^\s*(?:chr\.?|scf[._-]?|scaffold[._-]?)?"
    rf"(\d+|[A-Za-z][A-Za-z0-9._-]*?)(\d*)"
    rf"\s*(?:[:\-–]|\s+)({_NUM})\s*(?:[:\-–]|\s+)({_NUM})\s*$", _re.I)


def parse_region(q: str):
    """解析区间: '1:27000-70000' / 'Chr01 27,000-70,000' / 'chr6:6051000-6053000'
    -> (chrom, start, end)；不是区间则返回 None。"""
    m = _REGION_RE.match(q)
    if not m:
        return None
    chrom = normalize_chrom(m.group(1) + m.group(2))
    s = int(m.group(3).replace(",", ""))
    e = int(m.group(4).replace(",", ""))
    if s > e:
        s, e = e, s
    if not chrom or chrom.lower().startswith("glyma"):
        return None
    return chrom, s, e


def normalize_chrom(c: str) -> str:
    """'Chr01'/'chr1'/'1' -> '1'；scaffold 名原样。"""
    m = _re.match(r"^(?:chr\.?|scf[._-]?|scaffold[._-]?)?(\d+)$", c.strip(),
                  _re.I)
    return str(int(m.group(1))) if m else c.strip()


@app.route("/region")
def region_page():
    chrom = normalize_chrom(request.args.get("chrom", ""))
    try:
        start, end = int(request.args["start"]), int(request.args["end"])
    except (KeyError, ValueError):
        abort(400, description="需要参数 chrom, start, end")
    conn = _conn()
    cl = conn.execute("SELECT length FROM chroms WHERE seqid = ?",
                      (chrom,)).fetchone()
    if cl is None:
        conn.close()
        abort(404, description=f"染色体/contig 不存在: {chrom}")
    end = min(end, cl["length"])
    if start < 1:
        start = 1
    LIMIT = 500
    rows = [dict(r) for r in conn.execute(
        "SELECT gene_id, chrom, start, end, strand, "
        "substr(note,1,140) AS note FROM genes "
        "WHERE chrom = ? AND start <= ? AND end >= ? "
        "ORDER BY start LIMIT ?", (chrom, end, start, LIMIT + 1)).fetchall()]
    conn.close()
    truncated = len(rows) > LIMIT
    return render_template("region.html", chrom=chrom, start=start, end=end,
                           results=rows[:LIMIT], truncated=truncated,
                           region_len=end - start + 1)


@app.route("/search")
def search():
    q = request.args.get("q", "").strip()
    if not q:
        return redirect(url_for("index"))
    reg = parse_region(q)
    if reg:
        return redirect(url_for("region_page", chrom=reg[0],
                                start=reg[1], end=reg[2]))
    conn = _conn()
    ids = find_gene_ids(conn, q)
    conn.close()
    if len(ids) == 1:
        return redirect(url_for("gene_page", gene_id=ids[0]))
    if not ids:
        return render_template("search.html", q=q, results=[]), 404
    conn = _conn()
    results = [dict(r) for r in conn.execute(
        f"SELECT gene_id, chrom, start, end, strand, "
        f"substr(note,1,120) note FROM genes WHERE gene_id IN "
        f"({','.join('?'*len(ids))})", ids).fetchall()]
    conn.close()
    return render_template("search.html", q=q, results=results)


def _gene_or_404(gene_id):
    gid = normalize_gene_id(gene_id)
    conn = _conn()
    gene = load_gene(conn, gid)
    version = conn.execute(
        "SELECT value FROM meta WHERE key='annot_version'").fetchone()
    conn.close()
    if gene is None:
        abort(404, description=f"未找到基因: {gene_id}")
    return gene, (version[0] if version else "")


@app.route("/gene/<gene_id>")
def gene_page(gene_id):
    gene, version = _gene_or_404(gene_id)
    svg = gene_model_svg(gene)
    conn = _conn()
    grn = load_grn(conn, gene["gene_id"])
    conn.close()
    return render_template("gene.html", g=gene, version=version, svg=svg,
                           grn=grn)


def load_expr(conn, gene_id: str):
    """表达谱: 各组织 FPKM (按展示序), 附带组织定义。"""
    try:
        tissues = [dict(r) for r in conn.execute(
            "SELECT id, name, grp, label, stage, color, ord FROM tissues "
            "ORDER BY ord, id")]
        if not tissues:
            return None
        vals = {r["tissue_id"]: r["fpkm"] for r in conn.execute(
            "SELECT tissue_id, fpkm FROM expression WHERE gene_id = ?",
            (gene_id,))}
        if not vals:
            return None
        out = [{"id": t["id"], "name": t["name"], "grp": t["grp"],
                "label": t["label"], "stage": t["stage"], "color": t["color"],
                "fpkm": vals.get(t["id"])} for t in tissues]
        return {"gene_id": gene_id, "tissues": out,
                "max": max(vals.values()),
                "sum": round(sum(vals.values()), 2)}
    except sqlite3.OperationalError:     # tissues/expression 未导入
        return None


@app.route("/api/expr/<gene_id>")
def api_expr(gene_id):
    gene, _ = _gene_or_404(gene_id)
    conn = _conn()
    data = load_expr(conn, gene["gene_id"])
    conn.close()
    if data is None:
        return jsonify({"gene_id": gene["gene_id"], "tissues": [],
                        "message": "no expression data"}), 404
    return jsonify(data)


@app.route("/api/grn/<gene_id>")
def api_grn(gene_id):
    gene, _ = _gene_or_404(gene_id)
    conn = _conn()
    data = load_grn(conn, gene["gene_id"])
    conn.close()
    return jsonify({"gene_id": gene["gene_id"], **data})


@app.route("/api/gene/<gene_id>")
def api_gene(gene_id):
    gene, version = _gene_or_404(gene_id)
    return jsonify({"annotation_version": version, **gene})


@app.route("/api/seqview/<gene_id>")
def api_seqview(gene_id):
    """序列视图数据：着色片段 + 启动子 + CDS + 蛋白。?tx=<tx_id> 可切转录本"""
    gene, _ = _gene_or_404(gene_id)
    conn = _conn()
    try:
        tx = get_tx(conn, gene["gene_id"], request.args.get("tx"))
        if tx is None:
            abort(404, description=f"基因 {gene_id} 无转录本")
        data = build_seqview(conn, gene, tx)
    finally:
        conn.close()
    return jsonify(data)


@app.route("/api/region")
def api_region():
    try:
        chrom = request.args["chrom"]
        start = int(request.args["start"])
        end = int(request.args["end"])
    except (KeyError, ValueError):
        abort(400, description="需要参数 chrom, start, end")
    conn = _conn()
    rows = conn.execute(
        "SELECT gene_id, chrom, start, end, strand, note FROM genes "
        "WHERE chrom = ? AND start <= ? AND end >= ? ORDER BY start LIMIT 200",
        (chrom, end, start)).fetchall()
    conn.close()
    return jsonify({"region": f"{chrom}:{start}-{end}",
                    "genes": [dict(r) for r in rows]})


@app.route("/download/tx/<tx_id>/<kind>.fa")
def download_tx(tx_id, kind):
    """kind = cds | protein | genomic (含内含子,链感知) | promoter (上游2kb)"""
    if kind not in ("cds", "protein", "genomic", "promoter"):
        abort(404)
    conn = _conn()
    seq = desc = ""
    if kind in ("cds", "protein"):
        row = conn.execute(
            f"SELECT s.{kind}, t.gene_id FROM sequences s "
            f"JOIN transcripts t ON t.tx_id = s.tx_id WHERE s.tx_id = ?",
            (tx_id,)).fetchone()
        if row is not None:
            seq = row[kind] or ""
            desc = f"{tx_id} gene={row['gene_id']} {kind}"
    else:
        tx = conn.execute(
            "SELECT t.*, g.start AS gstart, g.end AS gend "
            "FROM transcripts t JOIN genes g ON g.gene_id = t.gene_id "
            "WHERE t.tx_id = ?", (tx_id,)).fetchone()
        if tx is not None:
            chrom, strand = tx["chrom"], tx["strand"]
            if kind == "genomic":
                gene = {"gene_id": tx["gene_id"], "chrom": chrom,
                        "start": tx["gstart"], "end": tx["gend"]}
                seq = slice_region(gene_region(conn, gene), tx["gstart"],
                                   tx["start"], tx["end"], strand)
                desc = (f"{tx_id} gene={tx['gene_id']} genomic "
                        f"Chr{chrom}:{tx['start']}-{tx['end']}{strand}")
            else:
                p = conn.execute("SELECT start, end FROM promoters "
                                 "WHERE tx_id = ?", (tx_id,)).fetchone()
                ps, pe = (p["start"], p["end"]) if p else (0, 0)
                seq = tx_promoter_seq(conn, tx_id)
                desc = (f"{tx_id} gene={tx['gene_id']} promoter "
                        f"Chr{chrom}:{ps}-{pe}{strand}")
    conn.close()
    if not seq:
        abort(404, description=f"无 {kind} 序列: {tx_id}")
    fa = f">{desc}\n" + "\n".join(
        seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"
    return Response(fa, mimetype="text/plain",
                    headers={"Content-Disposition":
                             f"attachment; filename={tx_id}.{kind}.fa"})


@app.route("/download/gene/<gene_id>/genomic.fa")
def download_gene(gene_id):
    gid = normalize_gene_id(gene_id)
    conn = _conn()
    g = conn.execute("SELECT * FROM genes WHERE gene_id = ?", (gid,)).fetchone()
    if g is None:
        conn.close()
        abort(404)
    seq = gene_region(conn, dict(g))
    conn.close()
    fa = (f">{gid} Chr{g['chrom']}:{g['start']}-{g['end']}+\n"
          + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    return Response(fa, mimetype="text/plain",
                    headers={"Content-Disposition":
                             f"attachment; filename={gid}.genomic.fa"})


# ---------------------------------------------------------------- BLAST
BLAST_DIR = os.path.join(HERE, "data", "blast")
BLAST_OK = {"blastn": "nt", "blastp": "nr", "blastx": "nr"}
NT_CHARS = _re.compile(r"^[ACGTUNRYWSKMBVDH.\-]+$", _re.I)
AA_CHARS = _re.compile(r"^[ACDEFGHIKLMNPQRSTVWXYU*.\-]+$", _re.I)


def _clean_fasta(raw: str):
    """去掉 FASTA 头与空白，返回 (序列, 错误)。"""
    lines = [l.strip() for l in raw.splitlines() if l.strip()]
    if not lines:
        return "", "请输入序列"
    seq = "".join(l for l in lines if not l.startswith(">"))
    seq = seq.replace(" ", "").upper()
    if len(seq) < 10:
        return "", "序列过短（<10）"
    return seq, ""


def run_blast(program: str, seq: str, evalue: float, max_hits: int):
    """执行本地 blast，返回 (rows, error)。rows 按 bitscore 降序。"""
    import subprocess
    import tempfile
    db = os.path.join(BLAST_DIR, BLAST_OK[program])
    if not (os.path.exists(db + ".nin") or os.path.exists(db + ".pin")):
        return None, "BLAST 库未构建，请运行 scripts/build_blast_dbs.py"
    pat = NT_CHARS if program in ("blastn", "blastx") else AA_CHARS
    if not pat.match(seq):
        return None, "序列含非法字符"
    qf = None
    try:
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as qf:
            qf.write(f">query\n{seq}\n")
        cmd = [program, "-query", qf.name, "-db", db,
               "-evalue", str(evalue), "-max_target_seqs", str(max_hits),
               "-outfmt",
               "6 qseqid sseqid pident length qlen slen qstart qend "
               "sstart send evalue bitscore",
               "-num_threads", "4"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if r.returncode != 0:
            return None, f"blast 运行失败: {r.stderr.strip()[:300]}"
        rows = []
        for line in r.stdout.splitlines():
            f = line.split("\t")
            if len(f) < 12:
                continue
            rows.append({
                "sseqid": f[1], "pident": float(f[2]), "alen": int(f[3]),
                "qlen": int(f[4]), "slen": int(f[5]),
                "qstart": int(f[6]), "qend": int(f[7]),
                "sstart": int(f[8]), "send": int(f[9]),
                "evalue": float(f[10]),
                "bitscore": float(f[11]),
            })
        rows.sort(key=lambda x: -x["bitscore"])
        return rows[:max_hits], ""
    finally:
        if qf and os.path.exists(qf.name):
            os.unlink(qf.name)


def annotate_hits(program, rows):
    """命中行补充: gene_id / 描述 / (blastn) 区间重叠基因。"""
    conn = _conn()
    out, seen = [], set()
    for r in rows:
        if r["sseqid"] in seen:
            continue
        seen.add(r["sseqid"])
        item = dict(r)
        if program == "blastn":
            item["genes"] = [dict(g) for g in conn.execute(
                "SELECT gene_id FROM genes WHERE chrom=? AND start<=? "
                "AND end>=? ORDER BY start LIMIT 10",
                (r["sseqid"], max(r["sstart"], r["send"]),
                 min(r["sstart"], r["send"]))).fetchall()]
            item["desc"] = f"Chr{r['sseqid']}, Wm82.a4.v1 assembly"
            item["main_gene"] = (item["genes"][0]["gene_id"]
                                 if item["genes"] else "")
        else:
            gid = r["sseqid"].rsplit(".", 1)[0]
            g = conn.execute(
                "SELECT gene_id, chrom, start, end FROM genes "
                "WHERE gene_id = ?", (gid,)).fetchone()
            item["main_gene"] = gid if g else ""
            item["chrom"] = g["chrom"] if g else ""
            item["genes"] = [{"gene_id": gid}] if g else []
        out.append(item)
    # 描述统一从 genes 表取 (蛋白命中)
    for item in out:
        if item["main_gene"]:
            n = conn.execute("SELECT substr(note,1,120) FROM genes "
                             "WHERE gene_id=?",
                             (item["main_gene"],)).fetchone()
            if n and n[0]:
                item["desc"] = n[0]
        item.setdefault("desc", "—")
    conn.close()
    return out


def hit_svg(hit, width=420):
    """单条命中的比对轨道图 (NCBI 风格): query 轴 + HSP 段。"""
    qlen = max(hit["qlen"], 1)
    def x(p):
        return (p - 1) / qlen * width
    s0, s1 = x(hit["qstart"]), x(hit["qend"])
    lo, hi = min(s0, s1), max(s0, s1)
    bs = hit["bitscore"]
    color = ("#c33" if bs >= 200 else "#e93" if bs >= 100
             else "#cc0" if bs >= 50 else "#9c9")
    return (f'<svg width="{width}" height="14" style="vertical-align:middle">'
            f'<line x1="0" y1="7" x2="{width}" y2="7" stroke="#bbb"/>'
            f'<rect x="{lo:.1f}" y="1.5" width="{max(hi-lo,2):.1f}" height="11"'
            f' fill="{color}" rx="2"/></svg>')


@app.route("/blast", methods=["GET", "POST"])
def blast():
    result = None
    form = {"program": "blastn", "sequence": "", "evalue": "1e-10",
            "max_hits": "100"}
    if request.method == "POST":
        form.update({k: request.form.get(k, "") for k in
                     ("program", "sequence", "evalue", "max_hits")})
        prog = form["program"]
        err = ""
        if prog not in BLAST_OK:
            err = "未知程序"
            rows = None
        else:
            seq, err = _clean_fasta(form["sequence"])
            rows = None
            if not err:
                try:
                    ev = float(form["evalue"])
                    mh = min(max(int(form["max_hits"]), 10), 500)
                except ValueError:
                    ev, mh, err = 1e-10, 100, "E-value/条数参数不合法"
                if not err:
                    rows, err = run_blast(prog, seq, ev, mh)
        if not err:
            ann = annotate_hits(prog, rows or [])
            qlen = rows[0]["qlen"] if rows else max(
                len("".join(form["sequence"].split())), 1)
            result = {"prog": prog, "rows": ann, "n": len(rows or []),
                      "qlen": qlen, "secs": None}
        else:
            result = {"prog": prog, "error": err}
    return render_template("blast.html", form=form, result=result)


app.jinja_env.globals.update(phytozome_url=phytozome_url, hit_svg=hit_svg)


@app.errorhandler(403)
def forbidden(e):
    return render_template("error.html", code=403,
                           msg=getattr(e, "description", "无权访问")), 403


@app.errorhandler(404)
def not_found(e):
    return render_template("error.html", code=404,
                           msg=getattr(e, "description", "页面不存在")), 404


@app.errorhandler(503)
def db_missing(e):
    return render_template("error.html", code=503,
                           msg=getattr(e, "description", "数据库不可用")), 503


if __name__ == "__main__":
    print(f"[app] 数据库: {DB_PATH}")
    print(f"[app] 基因组: {FASTA_PATH}")
    print(f"[app] 屏蔽网段: {', '.join(str(n) for n in BLOCK_NETS)}"
          f" (192.168 等其余网段放行)")
    print("[app] 启动中 -> http://127.0.0.1:5050  (Ctrl+C 停止)")
    app.run(host="0.0.0.0", port=5050, debug=False)
