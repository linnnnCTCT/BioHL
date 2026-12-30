# HL 00　计算规则与复现

在解压目录执行 `python predict.py --input DEV.csv --output pred.csv`。需要原接口提供的已有记录。只核验给定 WT 与 MUT 是否在给定的一基位置相差一个残基。编号用于查重和回写。分组信息、行序、其他替换及其是否缺测均不进入数值计算。输出 UTF-8 两列 `id,ddg`，12 位有效数字，不对预测值裁切。

## 先验的含义

- 20 种氨基酸的近似体积、内部环境倾向、疏水转移倾向、螺旋与链状构象偏好及有效电荷均为作者手工指定的固定数值。体积采用近似 Å³ 刻度。转移项和其余权重按目标单位给出启发式量级，未经标定。
- WT 中心两侧最多 7 个位置参与计算。中心附近的构象偏好、相邻 Gly/Pro、距末端的距离和疏水周期信号给出螺旋、延伸链、其他构象三个归一化权重。约 100° 的角步长和奇偶交替分别近似前两者的同面关系。邻域疏水密度和同面信号修正中心残基的内部环境先验。截短窗口不引入虚拟残基。
- 内部环境中，失去疏水转移收益、产生空腔和侧链拥挤分别计分，对体积增减取不同斜率。还考虑极性基团、芳环和电荷改变。表面环境的权重较小。二者按内部环境权重混合。局部电场与电荷差相乘，近似同号排斥和异号吸引。
- 主链项比较两种残基的构象偏好，单独处理 Gly 的构象自由度和 Pro 的约束。保守交换采用较小的基础代价。末端因子衰减总效应。具体常数、分支与运算次序由封存程序唯一确定。体积差和转移差的分段项用于描述方向不对称。
- 这些权重无法定位实际三维接触、精确氢键、远程相互作用或位点特异的解折叠行为。程序未估计每个蛋白的测量动态范围，极端数值与末端附近可能偏差较大。仅用于所分配既有数据的回顾性误差评估。

## 来源说明

以下按原包要求保留保管者的署名和改动说明。原数据未随本提交分发。下列文献和版本信息均由授权包提供，未访问链接。

- Kotaro Tsuboyama, Justas Dauparas, Jonathan Chen, Elodie Laine, Yasser Mohseni Behbahani, Jonathan J. Weinstein, Niall M. Mangan, Sergey Ovchinnikov, Gabriel J. Rocklin. [Mega-scale experimental analysis of protein folding stability in biology and design](https://doi.org/10.5281/zenodo.7992926), v2_230420. [论文](https://doi.org/10.1038/s41586-023-06328-6).
- Henry Dieckhaus, Michael Brocidiacono, Nicholas Z. Randolph, Brian Kuhlman. [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121), 2024. Kuhlman-Lab 公开整理版本 370f76ec62bd929f7425e311d8df04a0d094990f.
- RosettaCommons. [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale), f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508.
- 原始测量和汇编数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名许可。研究内部的盲评安排与原始许可分开。本次处理包括按官方分组选择单点替换，去除 wt，代号化、字段筛选，位置按 1 起算。标签采用原加载器的 float32 精度，取负号，正值表示去稳定化，单位 kcal/mol。辅助包仅提取已公开 WT AlphaFold 模型的主链坐标。未包含外部模型或第三方程序。保留本说明以标明来源和改动。
