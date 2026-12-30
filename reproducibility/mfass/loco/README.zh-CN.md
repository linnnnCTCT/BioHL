# MFASS 逐染色体留出复现包

[英文使用说明](README.md) · [原始聚合结果](archive/MFASS-R1-REF.csv) · [开发台账汇总](archive/MFASS-R1-REF-DEV.csv) · [本次复跑与原始值对照](results/comparison.csv)

本目录只覆盖 27,733 条实测记录的 MFASS-LOCO-R1 和 R1-REF。与 AlphaGenome 对齐的 27,504 条固定划分实验另见[原报告](../../../results/dna/mfass.md)。

**原 R1 仍为 HOLD，严格跨机检查未通过，原协议未评分。** R1-REF 是另行登记的保管机历史补充评估。原汇总表、代码、选择和失败记录保持原样。本次复跑不产生新的盲测证据。

本次复跑覆盖 H 全部 7,345 行和 LOCO 全部 27,733 行，两个方案均保留原生与统一读出。112 项聚合值与历史表按完整浮点数比较全部相等，最大绝对差为 0。两台机器型号不同，结果不改变原跨机验收结论。

## 先核对原件

- [A26](models/A26/entry.py) 和 [B30](models/B30/entry.py) 均从冻结归档原样提取。两组目录含依赖、常数、参数估计程序和原始 DEV 复现入口。未找到当时逐折拟合后的权重。
- [原任务指南](archive/GUIDE.md)、[A 组说明](archive/A-TRACK.md)、[B 组说明](archive/B-TRACK.md) 和[启动模板原文片段](archive/launch-excerpts.md)已保留。另有[两组各两条实际指令](archive/author-instructions.zh.md)，来自主项目已脱敏的开发和数值诊断记录。没有找到完整交互记录或单独的任务 Skill 文件。没有补写推测性内容。
- 对照[两组历史开发结果](archive/MFASS-R1-REF-DEV.csv)、[A 的实验笔记](models/A26/LAB_NOTES.md)和 [B 的失败分析](models/B30/BATCHES.md)。两组共六十项，均保留原始候选台账和批次承诺。另 58 个独立源码快照无法从冻结归档恢复。
- [历史评分函数](archive/metrics.py)从原记录恢复后与原登记 SHA-256 完全匹配。[锁定与跨机记录](provenance/original-receipts.json)是原审计的字段摘录。
- 现有存档没有原独立 H 或 24 折逐行预测矩阵。[本次分数](results/)均由固定种子复跑生成。即使汇总完全一致，也不能证明逐行字节与原机一致。

## 只复核成绩

在本目录使用 CPython 3.12.14 和所列依赖。先运行校验和离线核对，然后从原发布者下载表格。无需下载全基因组就能重算标签和已提供预测的全部指标。

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum --check SHA256SUMS
python -B check.py
python -B download.py .cache --tables-only
python -B verify_counts.py .cache
python -B rebuild.py .cache --tables-only
python -B check.py --cache .cache
python -B score.py .cache
```

[源文件记录](provenance/sources.json)固定了 KosuriLab 的清洗表、独立阳性清单、初版清洗脚本、初版重复计数和 UCSC hg19 参考的版本与摘要。独立计数复核检查发布表内的实测重复及阈值。没有把 1,239 条未知 v2 记录记为阴性。原始行、序列、位点和标签不随仓库分发。

[划分清单](provenance/split.csv)仅含可由公开表格重算的标识、自定义分区和留出折。取清洗表的完整 SHA-256 小写十六进制串、斜线和十进制物理行号拼接为 ASCII，首行为表头。再计算 SHA-256，取前 24 个十六进制字符，前加 `mv2-`。这是本次复现编号，不使用原保管端的内部标识。训练顺序、分组顺序和成员摘要的精确定义见[英文说明](README.md)。

## 从头复跑

使用支持 AVX2、FMA3 的 Linux x86-64 主机。并行四个任务时建议预留至少 16 GiB 内存。额外下载 hg19 2bit 约 816 MB。每次复跑指定空的新输出目录，避免覆盖旧结果。

```bash
python -B download.py .cache
python -B rebuild.py .cache
python -B replay.py .cache .cache/new-replay --jobs 4
python -B score.py .cache --scores .cache/new-replay --output .cache/new-comparison.csv
```

20,388 条 FIT 和 DEV 合并训练一次，先对共同留出的 6 条染色体评分并锁定。随后每次用其余 23 条染色体训练，覆盖全部 24 折。H-LOCO 直接从同一份折外预测中取出 H 成员。H 与 H-LOCO 共用记录。全量 LOCO 有 18 条染色体曾参与开发或选择。

原生和统一逻辑回归均为双向最终分数的均值。统一读出采用 381 维及 225 维固定表示，各方向分别在当折训练数据上标准化，类别权重平衡、L2 正则、C 为 1。原生方案使用了固定表示不具备的信息，二者差值不能全部归因于读出层。

合并 AP 保留全部 27,733 条记录。按折均值和样本数加权均值排除一个没有阳性的折，即 23 个有效折、27,721 条记录。另列梯形 PR 面积和独立 H 逐次去掉一条染色体后的配对 AP 差值范围。后者只反映成员敏感性。结果仅适用于既有报告实验的回顾性排序。
