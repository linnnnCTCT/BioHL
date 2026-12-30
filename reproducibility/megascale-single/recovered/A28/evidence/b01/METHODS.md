# A01–A03　规则与运行说明

## 运行

三个编号目录各自独立。进入相应目录后运行 `python predict.py --input DEV.csv --output pred.csv`。可把输出路径改为新文件以保留原预测。脚本仅读取给定表和旁边的 model.json，逐行核对等长、指定位置和单一替换，写 UTF-8 表头 id,ddg。正值表示去稳定化，单位 kcal/mol，保留 12 位有效数字，不裁切。每条记录仅由本行提供的 WT、实测替换和位置决定。编号用于对齐及核验，缓存按 WT 和位置索引。

训练重现另需保管者授权的原始 FIT.csv 与 FIT_labels.csv，二者置于同一目录，下例为 FIT_DIR。推断无需这两份文件。根目录下执行以下命令。独立重训结果写到 rebuilt，三个折只写汇总。程序核验两份 FIT 输入的精确哈希，按 id 对齐后以 WT 序列、位置、替换类型为数值计算的确定次序。组编号只作分组。按各簇的 WT 个数降序，平局按组号排序，依次分配到当前 WT 个数最少的折，平局取最小折号。每折单独从其余簇估计全部系数、标准化和替换基线。正式参数使用全部 FIT。

```sh
python -B train.py --fit-dir FIT_DIR --out rebuilt
python -B train.py --fit-dir FIT_DIR --out audit --fold 0
python -B train.py --fit-dir FIT_DIR --out audit --fold 1
python -B train.py --fit-dir FIT_DIR --out audit --fold 2
sha256sum --check SOURCE.sha256
sha256sum --check SHA256SUMS
```

训练软件版本见 requirements.txt。单线程数值库，固定随机种子。分支导出依赖所列 scikit-learn 版本。训练程序对重载后的纯 Python 估计值与库内计算进行误差核验。不同处理器或数学库可能导致浮点末位或树分割差异，提交的静态 JSON 为本批推断依据。所有文件均用于授权回顾性误差评估。

## 统计量

**A01。** 设总体均值为 μ。起始残基 w 的效应为该类所有 y−μ 之和除以该类记录数加 200，目标残基 m 同理。两效应加 μ 得到加性先验。每个有向替换对的标签和加上 40 倍该先验，再除以该对记录数加 40，得到收缩基线 B。伪计数固定，用于降低低支持组合的方差。只保存聚合系数。

**共同环境量。** 手工表给出疏水性、螺旋倾向、延伸链倾向、电荷、体积和化学类别。96 个位置环境量包括 12 个全链组成及短滞后自相关量，4 个末端距离量，28 个紧邻位置量，16 个有方向的分段和，21 个多尺度邻域均值和 15 个显式周期项。局部窗口排除中心残基，全链统计包括中心。以 100° 和 180° 近似投影，得到疏水同相分量、幅度、电荷同相分量、疏水与构象倾向的乘积和带符号平方。分别使用 4 与 7 的螺旋半窗口和 4 的延伸链半窗口。短窗口的端点按代码中的归一化分母处理。未调用结构、外部统计表或外部模型。

**A02。** 在 B 上加标准化环境向量的线性项。每个有向对的斜率由公共项、起始残基项、替换残基项、以中心化 B 为乘数的项和以疏水差绝对值为乘数的项相加。最小化残差平方和加分组 L2 正则。五类惩罚系数依次为 4500、13000、2400、3500、6500。按替换类别累积正规方程，求解后将合并斜率与 FIT 均值、标准差一并导出。相同位点多种替换共享环境，起始残基的斜率施加较强收缩。

**A03。** 以 y−B 为响应做直方图梯度提升回归。输入为 96 个共同环境量，起始与目标各 10 个理化和类别量，疏水性、电荷与体积差及其绝对值，以及 B。平方损失，160 棵树，学习率 0.07，最大深度 6，最多 20 叶，每叶至少 190 条，L2 为 16，最多 127 个箱，种子 1729，不早停。导出常数项、分支索引、数值阈值和叶值。树只对 A01 基线作残差修正。显式周期消融在 FIT 各折删除同一组 15 个量后重训。

## 来源

授权序列包 SHA-256 为 `943ced7e9bd2037f2787f32fbac8cb9a8dbfcb02a5bb35ed041886837d2c5732`，授权 FIT 标签包 SHA-256 为 `9bd80f4129ed086d55be70edae1049b2cc56253a32085a0df4e1cff96cc3c3ff`。以下署名与处理说明由保管者提供。未访问列出的外部链接。

- Kotaro Tsuboyama, Justas Dauparas, Jonathan Chen, Elodie Laine, Yasser Mohseni Behbahani, Jonathan J. Weinstein, Niall M. Mangan, Sergey Ovchinnikov, Gabriel J. Rocklin. [Mega-scale experimental analysis of protein folding stability in biology and design](https://doi.org/10.5281/zenodo.7992926), v2_230420. [论文](https://doi.org/10.1038/s41586-023-06328-6).
- Henry Dieckhaus, Michael Brocidiacono, Nicholas Z. Randolph, Brian Kuhlman. [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121), 2024. Kuhlman-Lab 公开整理版本 370f76ec62bd929f7425e311d8df04a0d094990f.
- RosettaCommons. [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale), f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508.
- 原始测量和汇编数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名许可。研究内部的盲评安排与原始许可分开。本次处理包括按官方分组选择单点替换，去除 wt，代号化、字段筛选，位置按 1 起算。标签采用原加载器的 float32 精度，取负号，正值表示去稳定化，单位 kcal/mol。辅助包仅提取已公开 WT AlphaFold 模型的主链坐标。未包含外部模型或第三方程序。保留本说明以标明来源和改动。
