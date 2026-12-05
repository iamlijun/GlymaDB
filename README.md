# GlymaDB — 大豆基因组数据网站/

Phytozome 风格的本地大豆 (Glycine max, Wm82.a4.v1) 基因数据查询服务。
输入基因 ID，返回注释、转录本结构、基因模型图、GO/结构域、CDS/蛋白序列。

## 目录结构

```
24_大豆基因组数据网站/
├── app.py               Flask 后端 (页面 + JSON API + 序列下载)
├── seqreader.py         基于字节索引的 FASTA 随机读取 (无 pysam 依赖)
├── pyproject.toml       依赖声明 (Flask)
├── data/soybean.db      sqlite 数据库 (build_db.py 生成, ~300 MB)
├── templates/           base / index / search / gene / error
├── static/style.css     Phytozome 风格样式
└── scripts/
    ├── build_db.py      GFF3+FASTA -> sqlite 建库
    ├── check_db.py      建库质量自检
    └── test_logic.py    数据层逻辑测试 (不依赖 Flask)
```

数据源：`../Genome/soybean.gff3` + `../Genome/soybean.fna`
(Phytozome v13 导出, annot-version Wm82.a4.v1)

## 使用

```bash
# 1) 安装依赖 (仅 Flask；未自动安装)
pip install flask          # 或: uv sync

# 2) 建库 (数据更新后重跑, 约 40 s)
python3 scripts/build_db.py

# 3) 回填结构域描述 (首次需联网 30-50 分钟; 之后秒级走本地缓存/domain_names 表)
python3 scripts/fetch_domain_desc.py            # 全部库
python3 scripts/fetch_domain_desc.py --only Pfam

# 4) 导入 DAP-seq 调控网络 (增量, 可重跑, 约 2 分钟)
python3 scripts/import_grn.py

# 5) 构建 BLAST 本地库 (14 s, 需 blast+; 增量, 可用 --rebuild-nt/--rebuild-nr)
python3 scripts/build_blast_dbs.py

# 5b) 导入 SoyOD eFP 表达谱 (3 s; 源文件在 ../soyod_efp_crawler/)
python3 scripts/import_expr.py

# 6) 启动服务
python3 app.py             # -> http://127.0.0.1:5050
```

### BLAST 页 (`/blast`)

- blastn → 基因组库 `nt`；blastp/blastx → 最长转录本蛋白库 `nr`
- 结果按 NCBI 风格：比对轨道图（按 bitscore 着色）+ 表格
  （**Gene ID 可点击进详情**、Subject、描述、Score、E-value、Identity、
  Aln len、Query cov.）；blastn 命中会反查区间重叠的注释基因

## 访问控制（黑名单）

默认**屏蔽 `10.0.0.0/8` 与 `172.16.0.0/12`** 两个网段（172.16–172.31），
其余网段（含 192.168）正常访问；本机 127.0.0.1 始终放行。被拒请求返回
403 页并在控制台记录来源 IP。调整黑名单：

```bash
SOY_BLOCK="10.0.0.0/8,172.16.0.0/12,203.0.113.0/24" python3 app.py
```

> 注：以 `request.remote_addr` 判定来源，服务需直连客户端（不要架在反向
> 代理后面，否则全部请求都显示为代理 IP）。

## 路由

| 地址                                              | 说明                                                        |
| ----------------------------------------------- | --------------------------------------------------------- |
| `/`                                             | 首页搜索框（基因 ID 或区间）                                          |
| `/search?q=Glyma.01G000100`                     | 基因：大小写、`.Wm82.a4.v1` 后缀、编号模糊均可                            |
| `/search?q=1:27000-70000`                       | 区间形式自动识别，跳转区间页                                            |
| `/region?chrom=1&start=27000&end=70000`         | 区间内基因列表（ID 可点击进详情）                                        |
| `/gene/<id>`                                    | 基因报告页：Summary / Gene Model / Domains / GO / Sequence Info / Regulation / Expression |
| `/blast`                                        | BLAST 搜索页 (GET 表单 / POST 运行)                              |
| `/api/gene/<id>`                                | JSON（转录本含 exons/introns/promoter 结构 + 序列），供程序调用           |
| `/api/seqview/<id>?tx=<tx_id>`                  | 序列视图 JSON：着色片段 + 启动子 + CDS + 蛋白                           |
| `/api/grn/<id>`                                 | 调控网络 JSON（上游 TF / 下游靶基因，含注释与证据分）                          |
| `/api/expr/<id>`                                | 表达谱 JSON（28 组织 FPKM + 大类/配色/排序）                             |
| `/api/region?chrom=6&start=6051000&end=6053000` | 区间查基因（基因组浏览器预留）                                           |
| `/download/tx/<tx_id>/<kind>.fa`                | kind = `cds` / `protein` / `genomic` / `promoter`         |
| `/download/gene/<id>/genomic.fa`                | 基因区间基因组序列                                                 |

**Sequence Info 页**：所选转录本 5′→3′ 全序列，CDS 绿 / 5′UTR 蓝 / 3′UTR 橙 /
内含子灰 / 启动子(−2 kb，链感知)紫，逐段 `title` 悬停显示坐标与长度；
多转录本下拉切换。**结构坐标一律取自 `exons`/`introns`/`promoters` 表**，
不做查询时推算；仅序列本体经字节索引从 FASTA 随机读取。

环境变量 `SOYDB` / `SOYFA` 可覆盖数据库与基因组路径。

## sqlite 表设计

| 表             | 内容                                                                                        |
| ------------- | ----------------------------------------------------------------------------------------- |
| `genes`       | gene_id, chrom, start, end, strand, note, ancestor, domains(JSON), go_terms(JSON)         |
| `transcripts` | tx_id, gene_id, 位置, longest, pacid, domains, go_terms, cds_len, prot_len, n_exons, n_cdss |

> `domains` JSON 为 `[[库, 登录号, 描述], ...]`。建库时描述从 GFF Note 抽取
> （InterPro/GO 带名称）；其余库（Pfam/PANTHER/SMART…）用
> `scripts/fetch_domain_desc.py` 经 EBI InterPro API 回填，可反复重跑、
> 自动跳过已填项。
> | `features` | 每转录本的 CDS / 5'UTR / 3'UTR 原始片段，rank 按转录方向排序 |
> | **`exons`** | (tx_id, rank, start, end, length) — 外显子 = CDS∪UTR 合并后的区间 |
> | **`introns`** | (tx_id, rank, start, end, length) — 相邻外显子间隙 |
> | **`promoters`** | (tx_id, chrom, strand, start, end, length) — 转录起始点上游 2 kb（链感知，染色体末端截断） |
> | `sequences` | 预抽取的 CDS 与蛋白序列 |
> | **`gseq`** | 基因全区间序列（正链, zlib 压缩 BLOB）——转录本/片段序列由它切片 |
> | **`pseq`** | 启动子序列（链感知, zlib 压缩 BLOB） |
> | **`domain_names`** | 结构域登录号名称表 (acc, db, name)——**重建库时保留**，建库自动预载应用 |
> | `chroms` | FASTA 字节索引 (offset/line_len/line_bytes)，仅建库与大区间兜底用 |
> | **`grn_edges`** | DAP-seq 调控网络边表 (tf, target, genie3, pcc, atdap, soydap, weight…)，来自 `Genome/soybean_GRN.txt`，`scripts/import_grn.py` 增量导入 |
| **`tissues`** | 表达谱组织定义 (28 个样品 → 10 大类: root/stem/leaf/leafbud/shoot_meristem/cotyledon/flo/pod/podseed/seed，含展示色与排序) |
| **`expression`** | 基因×组织 FPKM 长表 (gene_id, tissue_id, fpkm)，NA 不入库 |
> | `meta` | 注释版本、构建时间、GRN 统计等 |

> **运行时自包含**：页面与 API 的全部序列均来自 db 内 BLOB（已用"禁用 .fna"
> 模式验证与文件读取逐碱基一致），单文件 `soybean.db` 即可拷走部署。
> 注意：重建数据库会清空 API 回填的结构域描述，重跑
> `scripts/fetch_domain_desc.py` 会先走本地缓存 `data/domain_names.json` 秒级补齐。

> `exons` / `introns` 的 **rank 均按转录方向编号**：负链转录本 rank1 在最右端。
> 结构规模：外显子 560,910 · 内含子 474,654 · 启动子 86,251（5 个转录本贴染色体末端无启动子区间）。

### SQL 直查示例

```sql
-- 某基因最长转录本的外显子/内含子结构
SELECT e.rank, e.start, e.end, e.length AS exon_bp,
       i.length AS next_intron_bp
FROM transcripts t
LEFT JOIN exons e ON e.tx_id = t.tx_id
LEFT JOIN introns i ON i.tx_id = t.tx_id AND i.rank = e.rank
WHERE t.gene_id = 'Glyma.01G000100' AND t.longest = 1
ORDER BY e.rank;

-- 全基因组平均内含子长度
SELECT AVG(length) FROM introns;

-- 启动子序列（配合 seqreader 或 sqlite 外部取序）
SELECT start, end, length FROM promoters WHERE tx_id = 'Glyma.01G000100.1';
```

## 后期扩展约定

- 新数据（表达量、变异、单倍型、QTL 等）**新建表并入同一 db**，以
  `gene_id` / `tx_id` 为外键；不要改动已有表结构。
- 例：表达矩阵 → `expr(gene_id, tissue, value)`；VCF 摘要 → 用 **cyvcf2**
  在变异位点建 `variants(chrom, pos, ref, alt, ...)` 表，页面加 Tab 即可。
- 页面扩展：`templates/gene.html` 加 tabbox + `app.py` 加查询路由。
- 建库脚本幂等：重跑即全量重建。

## 已验证

- 52,872 基因 / 86,256 转录本 / 282 条 contig (978.4 Mb)
- CDS 长度均为 3 的倍数；蛋白与 Phytozome 注释一致 (oleosin 1 = 212 aa)
- 字节偏移法抽取的序列与逐行数真值完全一致
- 逻辑测试: `python3 scripts/test_logic.py`
