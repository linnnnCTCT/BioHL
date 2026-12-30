# A07–A09　复现与冻结规则

## 接口

分别进入 07、08、09 目录，运行 `python predict.py --input DEV.csv --output pred.csv`。用另一个输出文件名可保留提交的原始预测。程序只需要该目录的脚本、静态 model.json 和提供的输入表。逐行核验 WT、MUT 及一基位置，编号只用于查重和回写。输出 UTF-8 两列 id,ddg，12 位有效数字，不裁切。正值为去稳定化，单位 kcal/mol。推断不读取标签、分组或其他替换清单，不需要联网或外部模型。

离线重训时将授权原始 FIT.csv 和 FIT_labels.csv 置于同一目录，以下用 FIT_DIR 表示。代码先核对两份输入的 SHA-256，再按 id 对齐。数据按 WT、位置和替换类别确定数值运算次序。每簇以 WT 个数降序排列，平局按簇编号排序，依次放到当前 WT 最少的折，平局选最小折号。组号仅用于分组、交叉验证和按蛋白计算 FIT 内秩。预登记、程序和软件版本由 SOURCE.sha256 固定。各目录下的 LOCK.sha256 额外锁定各自的训练参数，联合清单为 LOCKS.sha256。以下命令在 ZIP 根目录执行。

```sh
sha256sum --check SHA256SUMS
sha256sum --check SOURCE.sha256
sha256sum --check LOCKS.sha256
for i in 07 08 09; do sha256sum --check "$i/LOCK.sha256"; done
python -B train.py --fit-dir FIT_DIR --out rebuilt
python -B train.py --fit-dir FIT_DIR --out audit --fold 0
python -B train.py --fit-dir FIT_DIR --out audit --fold 1
python -B train.py --fit-dir FIT_DIR --out audit --fold 2
```

软件版本见 requirements.txt。训练时采用单线程数值库，所有步骤均为确定性计算。不同硬件和数学库可能影响浮点末位，正式推断以封存的静态参数为准。

## A04 共用的环境模型

有向替换对基线 B 的先验为总体均值加起始残基效应和替换残基效应。效应取该类别中心化响应之和除以样本数加 200。每对的响应和加上 40 倍该先验，再除以该对样本数加 40。本批三种方法及共同对照的响应均取蛋白内标准化平均秩。

环境量沿用本组冻结的 96 个特征。全链组成和短滞后自相关 12 项、距末端 4 项、邻近位置 28 项、方向分段 16 项、多尺度均值 21 项、螺旋和延伸链的显式周期投影 15 项。环境计算仅读取给定 WT 和位置。每个有向对的标准化环境斜率由公共、起始、替换、中心化基线和疏水差绝对值五项叠加，L2 惩罚分别为 4500、13000、2400、3500、6500。共同对照 A04 用秩响应减 B 训练线性修正。

## A04　秩响应与量纲换算

在各训练蛋白内计算平均秩 r，记录数为 n，目标 q 为 √12 × ((r−0.5)/n−0.5)。用 q 重估基线与环境斜率，得到秩分数 u。每个训练折内用该折训练行的分数拟合 y = a + b exp(0.55u)，要求 b 为正。指数系数固定，允许高分一端有更宽的能量范围。直接用训练行定标可能低估跨蛋白误差。每个模型单独在 FIT 训练行上重估两个换算系数。推断对单条记录即可换算，不使用待评蛋白的秩或量程。

## A07　固定链式状态权重

对观测到的 WT 积分求和。21 个状态包含 1 个非规则状态、18 个螺旋相位和 2 个延伸链朝向。螺旋每步在 20° 相位格上前进 5 格，延伸链交替。非规则、螺旋、延伸链的保持权重分别为 0.72、0.88、0.79，跨段通过非规则状态重新开始。局部权重由固定的疏水性、两类构象倾向、Gly 和 Pro 指示量计算。相位与疏水性的耦合强度分别为 1.20 和 0.93。

用归一化的前向和后向递推计算位置边际量，同时计算略去当前位置证据时的边际量。每种提取螺旋与延伸链总权重、两种同向矩与两种幅度，另有边界变化、混合权重和局部电荷相互作用等 10 项。共 22 项附加到 A04 的 96 项上，以同一秩目标联合拟合。固定链势只提供与结构相关的近似信息，不识别真实接触或实际构象。

## A08　有向邻域统计项

在已拟合的共同 A04 秩模型上估计剩余量 q−u。不重新生成任何残基序列。对所有实际存在的间隔 k = 1 至 6，取 20×20 统计系数表 Uₖ，以 WT 从 N 到 C 的顺序索引。原残基为 w，已测替换为 m。若左侧有残基 l，则加 Uₖ(l,m)−Uₖ(l,w)。右侧有残基 r 则加 Uₖ(m,r)−Uₖ(w,r)。缺失的边界位置不加项。所有项同时作线性最小二乘拟合，惩罚为各间隔系数平方和乘以 2400 + 600(k−1)。对称对照将特征与其转置取均值，再以相同惩罚重训，相当于约束 Uₖ 等于其转置。表中系数为秩残差尺度上的关联，不能解读为实测接触自由能。

## A09　拟合替换对的低秩交互

对本折训练的 20×20 收缩秩基线 B 减去行均值及列均值，再加全矩阵均值。无观测单元按原收缩公式使用加性先验，不构造新的测量记录。对双中心化后的矩阵做奇异值分解，取前 4 个左、右方向。第 i 个方向的载荷乘以 (σᵢ/σ₁) 的四次方根。把 w 的 4 个左系数与 m 的 4 个右系数做外积再乘以 20，形成 16 个交互量。用 16×96 个交互量与标准化环境量的乘积拟合 A04 的秩剩余量 q−u，平方和惩罚系数为 60000。推断前将该修正精确合并到已有环境斜率表，故不需要分发训练行或在推断期再分解。奇异值能量份额仅描述聚合替换矩阵，不是对测量方差的解释比例。

A08、A09 均按两阶段顺序使用训练内的共同模型残差，可能低估剩余信号。对照的校准与修正均不使用留出标签。D−ILV 限原残基 I、L、V，取 D 减同一位置已测 I、L、V 替换的均值。所有配对只在实测两侧均存在时纳入核验。

## 来源

授权序列包 SHA-256 为 `943ced7e9bd2037f2787f32fbac8cb9a8dbfcb02a5bb35ed041886837d2c5732`，授权 FIT 标签包 SHA-256 为 `9bd80f4129ed086d55be70edae1049b2cc56253a32085a0df4e1cff96cc3c3ff`。以下署名和处理说明来自保管者，未访问列出的外部链接。

- Kotaro Tsuboyama, Justas Dauparas, Jonathan Chen, Elodie Laine, Yasser Mohseni Behbahani, Jonathan J. Weinstein, Niall M. Mangan, Sergey Ovchinnikov, Gabriel J. Rocklin. [Mega-scale experimental analysis of protein folding stability in biology and design](https://doi.org/10.5281/zenodo.7992926), v2_230420. [论文](https://doi.org/10.1038/s41586-023-06328-6).
- Henry Dieckhaus, Michael Brocidiacono, Nicholas Z. Randolph, Brian Kuhlman. [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121), 2024. Kuhlman-Lab 公开整理版本 370f76ec62bd929f7425e311d8df04a0d094990f.
- RosettaCommons. [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale), f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508.
- 原始测量和汇编数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名许可。研究内部的盲评安排与原始许可分开。本次处理包括按官方分组选择单点替换，去除 wt，代号化、字段筛选，位置按 1 起算。标签采用原加载器的 float32 精度，取负号，正值表示去稳定化，单位 kcal/mol。辅助包仅提取已公开 WT AlphaFold 模型的主链坐标。未包含外部模型或第三方程序。保留本说明以标明来源和改动。
