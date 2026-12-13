# 真实公开队列上的结构认证（realdata）

> 目的：把 IPFA 结构 sharp 认证从合成 certbench 搬到**真实公开数据**，并用独立大队列作为定理 T10-b 所要求的"外部信息"，实证锚定 T10 的理论结论。

## 1. 数据（均为本地已有的真实公开数据，非本轮下载）

| 队列 | 物种/平台 | 规模 | 本地内容 | 实验条件标签 |
|---|---|---|---|---|
| GSE138852 | 人，AD 小胶质 | 449 细胞 × 366 基因 | **真实 raw counts**（基因×细胞 CSV） | condition（AD 172 / 对照 ct 277）、stratum（high_LDAM 226 / low_LDAM 223） |
| GSE162610 | 小鼠，损伤，独立大队列 | 19,817 细胞 | 死亡分数（无 raw counts） | time（Uninjured/1dpi/3dpi/7dpi）、is_injured |

两队列物种不同、平台不同、扰动不同，构成合法的跨物种/跨平台独立设置。

## 2. 方法

- 人队列：raw counts → CP10k+log1p → signature 评分 → DeathDecision 锚点 logits L → 对预算网格 ρ∈{0.3,0.5,0.7,0.9} 逐细胞 `structural_sharp_set`（HiGHS 精确 LP）。
- 小鼠队列：本地仅保留死亡分数，用 `anchor_logits_from_scores` 直接重建锚点 L，再跑同一结构认证（19,817 细胞全量 LP 耗时约 426 s）。
- 认证判据与 T10 一致：锚点主导命运 k\* 满足 `sharp_lo_k* > max(sharp_hi_other)` 才认证，否则保留为未识别。
- 跨队列锚定（T10-b(ii) 独立数据源）：小鼠 Uninjured 组在 ρ=0.30 的非认证比例作为人队列的外部预算下限。

## 3. 结果

### 3.1 认证率随预算单调下降（两队列一致）

| ρ | 人 认证率 | 人 平均 sharp 宽 | 鼠 认证率 | 鼠 平均 sharp 宽 |
|---|---|---|---|---|
| 0.30 | 0.265 | 0.290 | 0.434 | 0.288 |
| 0.50 | 0.107 | 0.466 | 0.202 | 0.454 |
| 0.70 | 0.058 | 0.611 | 0.061 | 0.596 |
| 0.90 | 0.045 | 0.736 | 0.005 | 0.717 |

预算越大，sharp 盒越宽、认证越保守——结构认证在真实数据上行为与理论完全一致，且不依赖合成假设。

### 3.2 与独立实验条件的外部一致性（ρ=0.30）

- 人 stratum：high_LDAM 认证率 **0.305** > low_LDAM **0.224**。高 LDAM（脂滴累积）细胞的命运信号更明确，方向可解释。
- 人 condition：AD 0.250 与对照 0.274 接近，差异很小（诚实呈现，不夸大）。
- 鼠 time：Uninjured 0.493、1dpi 0.461、7dpi 0.432、3dpi 0.373；损伤后第 3 天命运最不确定，与急性重排期生物学直觉一致。

### 3.3 跨队列锚定

小鼠 Uninjured 组非认证率 = 1 − 0.493 = **0.507**，作为人队列预算下限，得到推荐预算 floor `[0.507, 0.507, 0.70, 0.90]`。即：仅看人队列自身会用 ρ=0.30，但独立外部队列显示真实歧义至少应推到 ≈0.51——这正是 T10"单队列信息不足、需外部信息"的实证落地。

## 4. 诚实局限（决定手稿口径，勿越界）

1. **没有细胞死亡命运的实验金标准**。死亡分数是模型输出，不能拿它当真值（循环论证）。本文检验的是认证与**独立实验条件标签**的一致性，不声称预测了真实死亡命运。
2. 小鼠队列本地无 raw counts，锚点从死亡分数重建，与人队列的"从 counts 到锚点"路径不完全相同。
3. 效应温和，condition 层面几乎无差异；只报告真实数字，不做显著性夸大。
4. **lineage barcode 全量数据（LARRY 2.07 GB）因当前网络客观不可下载（9.2 KB/s、NCBI range 超时），未直接接入 barcode 谱系**。本验证以跨物种/跨平台独立队列替代，回答的是 T10-b 的"独立数据源"路径，而非 barcode 路径。

## 5. 产物

- 模块：`demos/realdata.py`（已在 `__init__.py` 导出，8 个新单元测试，全量 69 passed）
- 驱动：`scripts/run_realdata.py`、`scripts/run_mouse_cohort.py`、`scripts/finish_mouse_anchor.py`、`scripts/make_realdata_figure.py`
- 图：`figures/Figure_realdata.pdf` / `.png`（投稿级矢量）
- 结果：`results/realdata_certification.csv`、`mouse_certification.csv`、`cross_cohort_anchor.csv`
