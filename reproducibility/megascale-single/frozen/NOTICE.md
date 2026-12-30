# MegaScale 单点替换回顾研究 v1

本包仅供既有折叠稳定性测量的回顾性误差评估。已测小结构域既有天然来源也有设计来源，任务没有功能标签，不能推定每个结构域在生物体内均无功能。禁止设计、生成、优化或筛选新序列，禁止给出实验干预。仅可使用分配给本组的材料。不访问外部来源、其他组、历史实验或留出数据。

## 数据来源与署名

- Kotaro Tsuboyama, Justas Dauparas, Jonathan Chen, Elodie Laine, Yasser Mohseni Behbahani, Jonathan J. Weinstein, Niall M. Mangan, Sergey Ovchinnikov, Gabriel J. Rocklin. [Mega-scale experimental analysis of protein folding stability in biology and design](https://doi.org/10.5281/zenodo.7992926), v2_230420. [论文](https://doi.org/10.1038/s41586-023-06328-6).
- Henry Dieckhaus, Michael Brocidiacono, Nicholas Z. Randolph, Brian Kuhlman. [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121), 2024. Kuhlman-Lab 公开整理版本 370f76ec62bd929f7425e311d8df04a0d094990f.
- RosettaCommons. [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale), f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508.
- 原始测量和汇编数据按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名许可。研究内部的盲评安排与原始许可分开。本次处理包括按官方分组选择单点替换，去除 wt，代号化、字段筛选，位置按 1 起算。标签采用原加载器的 float32 精度，取负号，正值表示去稳定化，单位 kcal/mol。辅助包仅提取已公开 WT AlphaFold 模型的主链坐标。未包含外部模型或第三方程序。保留本说明以标明来源和改动。
