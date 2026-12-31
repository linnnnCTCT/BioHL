# BioHL: 生物学启发式学习

BioHL 探索前沿语言模型能否将对生物数据的隐性理解转化为显性、可执行、可检验的算法和机制模型。我们使用 GPT-6.3 Astra，在 DNA、RNA 和蛋白质的七项生物学任务上进行启发式学习实验。项目以[翁家翌的 Heuristic Learning](https://trinkle23897.github.io/learning-beyond-gradients/)为方法基础；[life.zip](https://github.com/Open-SSI/life.zip) 是同期探索紧凑型生物学预测程序的相关工作。

[English](README.md) · [为什么做 BioHL？](#为什么做-biohl) · [两种策略](#两种启发式学习策略) · [七项任务](#七项任务) · [可复现材料](reproducibility/README.md)

## 为什么做 BioHL？

我们训练神经网络学习生物学规律，又花大量时间解释模型学到了什么。那为什么不让 AI 直接把这些规律写出来？

随着 DNA、蛋白质等原始生物数据开始进入部分前沿语言模型的训练，我们希望探索如何通过交互，引出模型对生物数据的隐性理解（implicit understanding of biological data）。HL 让模型编写程序、根据实验测量迭代，再冻结程序进行留出评测。除了预测精度，我们也关注它能否提出新的、可证伪的生物学机制假说。

## 两种启发式学习策略

| | A 组 · 开放式算法探索（Open-ended HL） | B 组 · 机制驱动建模（Mechanism-driven HL） |
|---|---|---|
| Astra 的任务 | 自主编写预测程序，尽可能提高预测精度 | 提出生物学或物理机制假说，写成可计算的方程 |
| 可用方法 | 特征工程、统计学习和其他非神经网络数值方法 | 可解释的数学模型、能量函数或动力学方程 |
| 参数拟合 | 可以使用训练数据拟合 | 可以拟合，每一项和参数都要有明确的机制解释 |
| 实验反馈 | 分析训练数据、开发集表现和失败案例，改进预测 | 用同样的证据检验和修正机制假说 |
| 最终产物 | 可独立运行的预测程序 | 可独立运行、可解释且可证伪的机制模型 |

部分早期实验另有限制。例如，发夹实验最早的物理规则组只能根据汇总反馈修改规则，后来两种茎区模型都可以拟合能量项。[方法名称与原始实验编号对照](data/methods.csv)

![BioHL 工作流程与两个代表性的同测试集结果](figures/biohl-overview-zh.svg)

## 七项任务

不同历史实验的拟合与反馈条件详见任务页；B 列包含早期机制或规则搜索。— 表示未正式测试。加粗仅表示本行最佳点值，不代表统计显著性；结构辅助对照获得额外输入。能量 MAE 单位为 kcal/mol。

| 类别 | 基准与任务 | 评测集 | 指标 | A · 开放式 HL | B · 机制/规则 HL | 对照 |
|---|---|---:|---|---|---|---|
| DNA | [Array Melt · ΔG₃₇ 回归](results/dna/array-melt.md) | 1,438 条发夹 | MAE ↓ | **0.1691**<br>岭回归 | 0.2171<br>茎区上下文模型 | 0.1831<br>论文存档 GNN<br>0.3267<br>重拟合 Rich |
| DNA | [MFASS · 剪接干扰](results/dna/mfass.md) | 9,275 条变异 | AP ↑ | 0.3741<br>剪接分类器 | — | **0.4717**<br>同记录 AlphaGenome 1 |
| DNA | [GSM355007 · 核小体富集](results/dna/nucleosome.md) | 2,407 条寡核苷酸 | Spearman ρ ↑ | **0.4538**<br>回归集成 | 0.3807<br>修订物理规则（独立搜索） | 0.4490<br>同特征岭回归 |
| 蛋白 | [MegaScale · 单突变 ΔΔG](results/protein/megascale.md) | 28 个蛋白 | Spearman ρ 中位数 ↑ | 0.6080<br>序列预测器 | 0.4915<br>稳定性规则 | 0.5504<br>纯序列树<br>**0.6501**<br>结构辅助树 |
| 蛋白 | [MegaScale · 双突变上位性](results/protein/megascale.md#double-mutant-epistasis) | 11,454 个循环 | 交互 MAE ↓ | 0.8433<br>交互模型 | 0.8460<br>竞争规则 | **0.6854**<br>独立树模型<br>0.7508<br>训练中位数 |
| 蛋白 | [植物蛋白二级结构三分类](results/protein/secondary-structure.md) | 28 条链 | 逐链平均 Q3 ↑ | — | 62.00%<br>修订结构规则 | **64.80%**<br>CNN<br>62.76%<br>初版规则 |
| RNA | [EternaBench · 化学反应性](results/rna/eternabench.md) | 377 个构建体 | 配对方向一致率 ↑ | — | 59.15%<br>修订反应性规则 | **59.91%**<br>初版规则<br>58.83%<br>校准 EternaFold B |

核小体与单突变对同输入简单对照的增益区间含零。RNA 初版规则的方向一致率较高，校准 EternaFold 的曲线误差更低；双突变交互与蛋白二级结构仍落后于对照。[全部分数](data/scores.csv) · [配对区间](data/paired.csv)

从 [SPURS 论文图 2 源表](https://www.nature.com/articles/s41467-025-67609-4#Fig2)复算单点突变的逐蛋白 Spearman ρ 中位数，ESM 为 0.45595，FT-ESM 为 0.69940，SPURS 为 0.82655。两项研究的 28 个蛋白名称一致。原文统计 28,312 条记录，BioHL 排除野生型对照后计分 28,172 条。SPURS 还使用了蛋白结构。[蛋白评测细节](results/protein/megascale.md)

## Array Melt · DNA 发夹折叠自由能预测

给出 DNA 序列和二级结构，预测 37 °C 下的折叠自由能 ΔG₃₇。我们沿用 [Ke 等的原始划分](https://github.com/GreenleafLab/nnn_paper/tree/3c1a7d86988c4fd040e210496f940f56aae883cc)。训练集有 24,979 条，开发集 1,315 条，测试集 1,438 条。

**开放式算法探索。** 结构特征岭回归的平均绝对误差（MAE）为 **0.1691 kcal/mol**，比[有监督学习的 GNN 结果 0.1831](https://github.com/GreenleafLab/nnn_paper/blob/nnn/01.5_Figure5.ipynb) 低 **7.66%**。两者都在校正后的自由能上计算原始 MAE。[评测细节](results/dna/array-melt.md)。

![Array Melt 开发集 MAE 随迭代的变化。30 个岭回归候选的最低 MAE 从 0.5306 降至 0.1795，46 个茎区能量模型从 0.3174 降至 0.2251。](figures/array-melt-iterations-zh.svg)

每个点代表一个候选程序在同一批 1,315 条开发集发夹上的 MAE，折线表示截至当时的最低值。[岭回归](reproducibility/array-melt/v7/A/results.csv)在第 20 次迭代扩大了缺陷两侧的观察范围，MAE 降至 **0.1824**。最后十次迭代又把它降到 **0.1795**。[茎区能量模型](reproducibility/array-melt/am-mech/evaluation/dev46.csv)分五批评估。两张图的刻度不同，横轴各自按候选程序的提交顺序排列。

**哪些改动降低了误差？** 在开发集上，保持岭回归的拟合方法不变，把 15 个粗略计数换成 12,674 个序列和结构特征，MAE 从 0.5306 降到 0.1916。接着和论文 GNN 一样，先预测焓和熔点，MAE 降到 0.1799。再按局部结构选择焓的表示，MAE 降到 0.1795。这组[开发集对照](results/dna/array-melt.md#development-comparisons)比较了岭回归的不同版本。

**机制驱动建模：从物理模型到可检验假说。** 茎区不对称模型比较发夹的自由端和顶环端。茎区上下文模型还考虑了缺陷两侧的连续配对。两者都允许观测到的自由能在弱折叠时逐渐趋于平缓。茎区上下文模型的测试 MAE 为 **0.2171**，比[论文表 1](https://www.nature.com/articles/s41467-025-60455-4.pdf#page=11) 的 Rich 模型（0.35）低约 **38%**，仍高于 GNN。

和本次用训练数据重拟合的 Rich 参照相比，MAE 低 **33.6%**，配对差为 −0.1097 kcal/mol，95% 区间为 [−0.1292, −0.0918]。Astra 提出了茎区不对称性、缺陷局部配对环境与弱折叠非线性响应等候选能量修正。它们是待验证的机制假说，而非已经发现的新物理定律。

我们先匹配发夹的类别和二级结构，再要求碱基组成和两侧支架都相同。对 182 组发夹等权计算，初版规则判断自由能高低的正确率为 55.1%，岭回归为 83.8%。测试集的类别与结构组合在训练集中均有覆盖。[匹配对照分析](results/dna/array-melt.md#what-the-matched-pairs-show)。

## MFASS · 剪接变异效应预测

![MFASS 各轮开发集 AP。剪接分类器在第 10 轮达到 0.4145。另一项 LOCO 研究中，序列集成模型和剪接竞争模型在第 6 轮分别达到 0.3236 和 0.2595。](figures/mfass-iterations-zh.svg)

每个点表示该组**当轮最高的开发集平均精确率（AP）**。[左图](reproducibility/mfass/v33/history/candidates.csv)中，第 0 轮是各组共用的初版规则，AP 为 **0.3556**。第 10 轮，剪接分类器达到 **0.4145**。[右图](reproducibility/mfass/loco/archive/MFASS-R1-REF-DEV.csv)中，序列集成模型在第 5 轮合并浅树和逻辑回归的预测，AP 达到 **0.3205**。两图的开发集和纵轴刻度不同。下表另列留出染色体上的 AUPRC。

**同一批变异上的比较。** 测试集有 9,275 条变异，其中 381 条的外显子包含率下降达到阳性标准。剪接分类器的 AP 为 **0.3741**。在这批记录上重算 [AlphaGenome 1 的存档预测](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb)，AP 为 **0.4717**。两者的[配对差](data/paired.csv)为 −0.0977，95% 区间为 [−0.1435, −0.0528]。

**留一染色体交叉验证（LOCO）。** 两种 HL 策略均完成 24 折，汇总 27,733 条折外预测。下表与 [IsoAlign 表 6](https://arxiv.org/html/2611.00241v1#A2.T6) 的结果进行对照。

| 模型 | AUPRC ↑ |
|---|---:|
| *BioHL 原生预测器（27,733 条）* | |
| 开放式算法探索 | **0.3796** |
| 机制驱动建模 | 0.3203 |
| *IsoAlign CLS 分类头（28,972 条）* | |
| DNABERT-2 | 0.05 |
| Caduceus-PS | 0.13 |
| NTv3-650M | 0.08 |
| Evo2-1B-base | 0.16 |
| Evo2-7B-base | 0.13 |
| NTv2-500M | 0.05 |
| NTv2-500M + DP-JEPA (CLIP) | 0.18 |
| AlphaGenome | 0.32 |
| AlphaGenome + DP-JEPA (CLIP) | **0.36** |

HL 使用原生预测程序及梯形积分 AUPRC；预训练模型使用 IsoAlign 的 CLS 逻辑回归读出（参考与变异序列表示之差）。加粗表示各研究内的最佳结果。BioHL 在固定环境下汇总 27,733 条变异的 AUPRC（1,050 条阳性，排除 1,239 条无有效 v2 标签的记录），含 18 条参与过开发的染色体；IsoAlign 报告 28,972 条。两者采用不同样本集合和读出协议，不作跨研究排名。[六条染色体独立留出、AP、其他读出方式与计分方法](results/dna/mfass.md)

## 与翁家翌的 HL 及 life.zip 有什么区别

[翁家翌的启发式学习](https://trinkle23897.github.io/learning-beyond-gradients/)让智能体根据反馈改写程序。他的[后续实验](https://trinkle23897.github.io/beating-neural-nets/)包括 ImageNet 和围棋。BioHL 把这个过程用在生物学实测数据上，还通过匹配实验检验模型提出的方程在相似背景下能否判断变化方向。

[life.zip](https://github.com/Open-SSI/life.zip) 用单个 NumPy 表达式实现每个预测器，统计包含权重的字节数。蛋白和组织任务用了蒸馏神经网络。BioHL 评估非神经程序的预测误差和排序能力，也检查局部配对结果。两个项目采用不同的基准任务。

## 复现与验证

运行 `python3 verify.py` 可离线核查[汇总分数](data/scores.csv)、[配对区间](data/paired.csv)、[文献对照](data/references.csv)、中英文首页与图表。该命令不是全部模型的端到端重跑；重放冻结预测器、数据重建与原始任务 Prompt / Skill / 迭代轨迹请参阅[逐任务复现材料](reproducibility/README.md)。

Array Melt 精确重放 19,271 个历史预测值；MFASS R1-REF 复现 112 项汇总指标；MegaScale 单突变原 TEST 预测独立复算。其他任务的材料覆盖情况在复现清单中列明。[许可状态](LICENSE_STATUS.md)。
