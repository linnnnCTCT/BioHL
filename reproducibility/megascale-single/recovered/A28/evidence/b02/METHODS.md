# A04–A06　复现与冻结规则

## 接口

分别进入 04、05、06 目录，运行 `python predict.py --input DEV.csv --output pred.csv`。用另一个输出文件名可保留提交的原始预测。程序只需要该目录的脚本、静态 model.json 和提供的输入表。逐行核验 WT、MUT 及一基位置，编号只用于查重和回写。输出 UTF-8 两列 id,ddg，12 位有效数字，不裁切。正值为去稳定化，单位 kcal/mol。推断不读取标签、分组或其他替换清单，不需要联网或外部模型。

离线重训时将授权原始 FIT.csv 和 FIT_labels.csv 置于同一目录，以下用 FIT_DIR 表示。代码先核对两份输入的 SHA-256，再按 id 对齐。数据按 WT、位置和替换类别确定数值运算次序。每簇以 WT 个数降序排列，平局按簇编号排序，依次放到当前 WT 最少的折，平局选最小折号。组号仅用于分组、交叉验证和按蛋白计算 FIT 内秩。预登记、程序和软件版本由 SOURCE.sha256 固定。各目录下的 LOCK.sha256 额外锁定各自的训练参数，联合清单为 LOCKS.sha256。以下命令在 ZIP 根目录执行。

```sh
sha256sum --check SHA256SUMS
sha256sum --check SOURCE.sha256
sha256sum --check LOCKS.sha256
for i in 04 05 06; do sha256sum --check "$i/LOCK.sha256"; done
python -B train.py --fit-dir FIT_DIR --out rebuilt
python -B train.py --fit-dir FIT_DIR --out audit --fold 0
python -B train.py --fit-dir FIT_DIR --out audit --fold 1
python -B train.py --fit-dir FIT_DIR --out audit --fold 2
```

软件版本见 requirements.txt。训练时采用单线程数值库，固定随机种子。树导出使用所列软件版本。不同硬件和数学库可能影响末位或树分割，正式推断以封存的静态参数为准。

## 共同对照 A02

有向替换对基线 B 的先验为总体均值加起始残基效应和替换残基效应。效应取该类别中心化响应之和除以样本数加 200。每对的响应和加上 40 倍该先验，再除以该对样本数加 40。A04 的响应是标准化秩，其他为实测能量。

环境量沿用本组冻结的 96 个特征。全链组成和短滞后自相关 12 项、距末端 4 项、邻近位置 28 项、方向分段 16 项、多尺度均值 21 项、螺旋和延伸链的显式周期投影 15 项。环境计算仅读取给定 WT 和位置。每个有向对的标准化环境斜率由公共、起始、替换、中心化基线和疏水差绝对值五项叠加，L2 惩罚分别为 4500、13000、2400、3500、6500。A02 用实测值减 B 训练线性修正。

## A04　秩响应与量纲换算

在各训练蛋白内计算平均秩 r，记录数为 n，目标 q 为 √12 × ((r−0.5)/n−0.5)。用 q 重估基线与环境斜率，得到秩分数 u。每个训练折内用该折训练行的分数拟合 y = a + b exp(0.55u)，要求 b 为正。指数系数固定，允许高分一端有更宽的能量范围。直接用训练行定标可能低估跨蛋白误差。另用相同训练行拟合线性换算，作 FIT 折内对照。推断对单条记录即可换算，不使用待评蛋白的秩或量程。

## A05　固定链式状态权重

对观测到的 WT 积分求和。21 个状态包含 1 个非规则状态、18 个螺旋相位和 2 个延伸链朝向。螺旋每步在 20° 相位格上前进 5 格，延伸链交替。非规则、螺旋、延伸链的保持权重分别为 0.72、0.88、0.79，跨段通过非规则状态重新开始。局部权重由固定的疏水性、两类构象倾向、Gly 和 Pro 指示量计算。相位与疏水性的耦合强度分别为 1.20 和 0.93。

用归一化的前向和后向递推计算位置边际量，同时计算略去当前位置证据时的边际量。每种提取螺旋与延伸链总权重、两种同向矩与两种幅度，另有边界变化、混合权重和局部电荷相互作用等 10 项。共 22 项附加到 A02 再训练。固定链势只提供与结构相关的近似信息，不识别真实接触或实际构象。

## A06　位点平均与差异分解

训练行的剩余量为 y−B。按 FIT 训练蛋白与位置取剩余量均值 U，使每个位点为共有项提供一个训练目标。以 WT 残基的 10 个理化和类别量、96 个环境量拟合 U。采用直方图梯度提升，平方损失、135 棵树、学习率 0.060、深度上限 5、最多 13 叶、每叶至少 45 个位点、L2 为 8、最多 127 个箱、种子 1771、不早停。线性差异项以 y−B−U 为目标，用共同环境斜率模型拟合。最终输出 B 加两项预测。可测替换的覆盖情况可能影响训练均值 U。既不保存任何位点的实测均值，也不使用同位点记录数或身份作为特征。

## 来源

授权序列包 SHA-256 为 `943ced7e9bd2037f2787f32fbac8cb9a8dbfcb02a5bb35ed041886837d2c5732`，授权 FIT 标签包 SHA-256 为 `9bd80f4129ed086d55be70edae1049b2cc56253a32085a0df4e1cff96cc3c3ff`。以下署名和处理说明来自保管者，未访问列出的外部链接。

- Kotaro Tsuboyama, Justas Dauparas, Jonathan Chen, Elodie Laine, Yasser Mohseni Behbahani, Jonathan J. Weinstein, Niall M. Mangan, Sergey Ovchinnikov, Gabriel J. Rocklin. [Mega-scale experimental analysis of protein folding stability in biology and design](https://doi.org/10.5281/zenodo.7992926), v2_230420. [论文](https://doi.org/10.1038/s41586-023-06328-6).
- Henry Dieckhaus, Michael Brocidiacono, Nicholas Z. Randolph, Brian Kuhlman. [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121), 2024. Kuhlman-Lab 公开整理版本 370f76ec62bd929f7425e311d8df04a0d094990f.
- RosettaCommons. [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale), f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508.
- 原始测量和汇编数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名许可。研究内部的盲评安排与原始许可分开。本次处理包括按官方分组选择单点替换，去除 wt，代号化、字段筛选，位置按 1 起算。标签采用原加载器的 float32 精度，取负号，正值表示去稳定化，单位 kcal/mol。辅助包仅提取已公开 WT AlphaFold 模型的主链坐标。未包含外部模型或第三方程序。保留本说明以标明来源和改动。
