# BioHL · 生物学基准上的启发式学习

BioHL 探索 AI 模型能否将对生物数据的隐性理解转化为显性、可执行、可检验的规则。项目以[翁家翌的启发式学习](https://trinkle23897.github.io/learning-beyond-gradients/)为方法基础。[life.zip](https://github.com/Open-SSI/life.zip) 是同期探索紧凑型生物学预测程序的相关工作。

[English](README.md) · [为什么做 BioHL？](#为什么做-biohl) · [两种策略](#两种启发式学习策略) · [七项任务](#七项任务) · [实验分数](data/scores.csv) · [文献对照](data/references.csv) · [复核说明](data/README.md) · [可复现材料](reproducibility/README.md)

## 为什么做 BioHL？

DNA、蛋白质序列等原始生物数据正在与科学文本一起进入通用模型的预训练语料。那么，我们应该如何与模型交互，才能引出它借助这些数据可能习得的隐性理解（implicit understanding of biological data）？

启发式学习（Heuristic Learning，HL）提供了一种探索思路。与其让模型直接给出预测，不如让它编写程序，用真实实验数据检验，再根据反馈不断修改代码。这样得到的程序可以被审查、独立运行，并在新的数据上验证。目标不仅是提高预测精度，也希望从中发现新的生物学模式，提出可证伪的机制假说。

BioHL 在 DNA、蛋白质和 RNA 的七项任务上评估 Astra，采用两种策略：**开放式算法探索**寻找有效的非神经网络预测算法，**机制驱动建模**则把生物学或物理机制假说转化为可计算的数学模型。两种策略都允许拟合参数。

**复现材料。** 七项基准已按任务整理可恢复的原预测程序、参数、数据构建与精确划分、逐样本预测、HL 原始任务指令和迭代记录。Array Melt 精确重放 19,271 个历史预测值；MFASS R1-REF 全部 112 项汇总指标复现；MegaScale 单突变的原始 TEST 预测已独立复算。[查看各任务复现材料。](reproducibility/README.md)

## Array Melt · DNA 发夹折叠自由能预测

给出 DNA 序列和二级结构，预测 37 °C 下的折叠自由能 ΔG₃₇。我们沿用 [Ke 等的原始划分](https://github.com/GreenleafLab/nnn_paper/tree/3c1a7d86988c4fd040e210496f940f56aae883cc)。训练集有 24,979 条，开发集 1,315 条，测试集 1,438 条。

**开放式算法探索。** 结构特征岭回归的平均绝对误差（MAE）为 **0.1691 kcal/mol**，比[有监督学习的 GNN 结果 0.1831](https://github.com/GreenleafLab/nnn_paper/blob/nnn/01.5_Figure5.ipynb) 低 **7.66%**。两者都在校正后的自由能上计算原始 MAE。[评测细节](results/dna/array-melt.md)。

![Array Melt 开发集 MAE 随迭代的变化。30 个岭回归候选的最低 MAE 从 0.5306 降至 0.1795，46 个茎区能量模型从 0.3174 降至 0.2251。](figures/array-melt-iterations-zh.svg)

每个点代表一个候选程序在同一批 1,315 条开发集发夹上的 MAE，折线表示截至当时的最低值。[岭回归](reproducibility/array-melt/v7/A/results.csv)在第 20 次迭代扩大了缺陷两侧的观察范围，MAE 降至 **0.1824**。最后十次迭代又把它降到 **0.1795**。[茎区能量模型](reproducibility/array-melt/am-mech/evaluation/dev46.csv)分五批评估。两张图的刻度不同，横轴各自按候选程序的提交顺序排列。

**哪些改动降低了误差？** 在开发集上，保持岭回归的拟合方法不变，把 15 个粗略计数换成 12,674 个序列和结构特征，MAE 从 0.5306 降到 0.1916。接着和论文 GNN 一样，先预测焓和熔点，MAE 降到 0.1799。再按局部结构选择焓的表示，MAE 降到 0.1795。这组[开发集对照](results/dna/array-melt.md#development-comparisons)比较了岭回归的不同版本。

**机制驱动建模。** 茎区不对称模型比较发夹的自由端和顶环端。茎区上下文模型还考虑了缺陷两侧的连续配对。两者都允许观测到的自由能在弱折叠时逐渐趋于平缓。茎区上下文模型的测试 MAE 为 **0.2171**，比[论文表 1](https://www.nature.com/articles/s41467-025-60455-4.pdf#page=11) 的 Rich 模型（0.35）低约 **38%**，仍高于 GNN。

和本次用训练数据重拟合的 Rich 参照相比，MAE 低 **33.6%**，配对差为 −0.1097 kcal/mol，95% 区间为 [−0.1292, −0.0918]。

我们先匹配发夹的类别和二级结构，再要求碱基组成和两侧支架都相同。对 182 组发夹等权计算，初版规则判断自由能高低的正确率为 55.1%，岭回归为 83.8%。测试集的类别与结构组合在训练集中均有覆盖。[匹配对照分析](results/dna/array-melt.md#what-the-matched-pairs-show)。

## MFASS · 剪接变异效应预测

![MFASS 各轮开发集 AP。剪接分类器在第 10 轮达到 0.4145。另一项 LOCO 研究中，序列集成模型和剪接竞争模型在第 6 轮分别达到 0.3236 和 0.2595。](figures/mfass-iterations-zh.svg)

每个点表示该组**当轮最高的开发集平均精确率（AP）**。[左图](reproducibility/mfass/v33/history/candidates.csv)中，第 0 轮是各组共用的初版规则，AP 为 **0.3556**。第 10 轮，剪接分类器达到 **0.4145**。[右图](reproducibility/mfass/loco/archive/MFASS-R1-REF-DEV.csv)中，序列集成模型在第 5 轮合并浅树和逻辑回归的预测，AP 达到 **0.3205**。两图的开发集和纵轴刻度不同。下表另列留出染色体上的 AUPRC。

**同一批变异上的比较。** 测试集有 9,275 条变异，其中 381 条的外显子包含率下降达到阳性标准。剪接分类器的 AP 为 **0.3741**。在这批记录上重算 [AlphaGenome 1 的存档预测](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb)，AP 为 **0.4717**。两者的[配对差](data/paired.csv)为 −0.0977，95% 区间为 [−0.1435, −0.0528]。

**留一染色体交叉验证（LOCO）。** 两种 HL 策略均完成 24 折，汇总 27,733 条折外预测。下表与 [IsoAlign 表 6](https://arxiv.org/html/2611.00241v1#A2.T6) 的结果进行对照。

| 模型 | AUPRC ↑ |
|---|---:|
| 开放式算法探索 | **0.3796** |
| 机制驱动建模 | 0.3203 |
| DNABERT-2 | 0.05 |
| Caduceus-PS | 0.13 |
| NTv3-650M | 0.08 |
| Evo2-1B-base | 0.16 |
| Evo2-7B-base | 0.13 |
| NTv2-500M | 0.05 |
| NTv2-500M + DP-JEPA (CLIP) | 0.18 |
| AlphaGenome | 0.32 |
| AlphaGenome + DP-JEPA (CLIP) | **0.36** |

HL 使用原生预测程序及梯形积分 AUPRC；预训练模型使用 IsoAlign 的 CLS 逻辑回归读出（参考与变异序列表示之差）。加粗表示各研究内的最佳结果。BioHL 在固定环境下汇总 27,733 条变异的 AUPRC（1,050 条阳性，排除 1,239 条无有效 v2 标签的记录），含 18 条参与过开发的染色体；IsoAlign 报告 28,972 条。本表为不同评测协议下的结果对照。[六条染色体独立留出、AP、其他读出方式与计分方法](results/dna/mfass.md)

## 两种启发式学习策略

| | A 组 · 开放式算法探索（Open-ended HL） | B 组 · 机制驱动建模（Mechanism-driven HL） |
|---|---|---|
| Astra 的任务 | 自主编写预测程序，尽可能提高预测精度 | 提出生物学或物理机制假说，写成可计算的方程 |
| 可用方法 | 特征工程、统计学习和其他非神经网络数值方法 | 可解释的数学模型、能量函数或动力学方程 |
| 参数拟合 | 可以使用训练数据拟合 | 可以拟合，每一项和参数都要有明确的机制解释 |
| 实验反馈 | 分析训练数据、开发集表现和失败案例，改进预测 | 用同样的证据检验和修正机制假说 |
| 最终产物 | 可独立运行的预测程序 | 可独立运行、可解释且可证伪的机制模型 |

部分早期实验另有限制。例如，发夹实验最早的物理规则组只能根据汇总反馈修改规则，后来两种茎区模型都可以拟合能量项。[方法名称与原始实验编号对照](data/methods.csv)

## 七项任务

任务链接指向评测方法和分数来源。箭头表示指标的优劣方向，能量误差单位为 kcal/mol。

| 类别 | 基准与任务 | 评测集 | 指标 | HL | 对照 |
|---|---|---:|---|---|---|
| DNA | [Array Melt · ΔG₃₇ 回归](results/dna/array-melt.md) | 1,438 条发夹 | MAE ↓ | **0.1691**<br>结构特征岭回归 | 0.1831<br>论文存档 GNN |
| DNA | [MFASS · 剪接干扰预测](results/dna/mfass.md) | 9,275 条变异 | AP ↑ | 0.3741<br>剪接分类器 | **0.4717**<br>同记录 AlphaGenome 1 |
| DNA | [GSM355007 · 核小体富集预测](results/dna/nucleosome.md) | 2,407 条寡核苷酸 | Spearman ρ ↑ | **0.4538**<br>回归集成模型 | 0.4490<br>同特征岭回归 |
| 蛋白 | [MegaScale · 单点突变 ΔΔG 预测](results/protein/megascale.md) | 28 个蛋白 | Spearman ρ 中位数 ↑ | **0.6080**<br>序列预测模型 | 0.5504<br>纯序列提升树 |
| 蛋白 | [MegaScale · 双点突变上位性预测](results/protein/megascale.md#double-mutant-epistasis) | 11,454 个循环 | 交互 MAE ↓ | 0.8433<br>交互模型 | **0.7508**<br>训练集全局中位数 |
| 蛋白 | [植物蛋白二级结构三分类](results/protein/secondary-structure.md) | 28 条链 | 逐链平均 Q3 ↑ | 62.00%<br>修订结构规则 | **64.80%**<br>卷积网络 |
| RNA | [EternaBench · 化学反应性预测](results/rna/eternabench.md) | 377 个构建体 | 配对方向一致率 ↑ | 59.15%<br>修订反应性规则 | **59.91%**<br>初版反应性规则 |

从 [SPURS 论文图 2 源表](https://www.nature.com/articles/s41467-025-67609-4#Fig2)复算单点突变的逐蛋白 Spearman ρ 中位数，ESM 为 **0.45595**，FT-ESM 为 **0.69940**，SPURS 为 **0.82655**。两项研究的 28 个蛋白名称一致。原文统计 28,312 条记录，BioHL 排除野生型对照后计分 28,172 条。SPURS 还使用了蛋白结构。[蛋白评测细节](results/protein/megascale.md)

## 与翁家翌的 HL 及 life.zip 有什么区别

[翁家翌的启发式学习](https://trinkle23897.github.io/learning-beyond-gradients/)让智能体根据反馈改写程序。他的[后续实验](https://trinkle23897.github.io/beating-neural-nets/)包括 ImageNet 和围棋。BioHL 把这个过程用在生物学实测数据上，还通过匹配实验检验模型提出的方程在相似背景下能否判断变化方向。

[life.zip](https://github.com/Open-SSI/life.zip) 用单个 NumPy 表达式实现每个预测器，统计包含权重的字节数。蛋白和组织任务用了蒸馏神经网络。BioHL 评估非神经程序的预测误差和排序能力，也检查局部配对结果。两个项目采用不同的基准任务。

在仓库根目录运行 `python3 verify.py` 即可离线核对[汇总分数](data/scores.csv)、[配对区间](data/paired.csv)和[文献对照](data/references.csv)。脚本也会检查中英文首页和图表。[可复现材料](reproducibility/README.md) 已分任务收录原冻结预测程序、参数、逐条分数、公共数据重建脚本及原始任务与迭代记录等可恢复材料。各任务的材料覆盖情况及原始实验数据入口见复现目录。
