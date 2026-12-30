# 复算范围和资料字典

解压后进入 v6 目录。index.html 为离线报告，README.md 为同一正文。无需外网即可核对清单，运行复算脚本需要本地 Python 及列明的库。

~~~sh
sha256sum -c SHA256SUMS
python3 -B score_numeric.py
python3 -B verify_summary.py
python3 -B figures.py
~~~

本次在 Linux x86-64 的 Python 3.12.14、NumPy 2.3.5、pandas 2.2.3、SciPy 1.17.0、Matplotlib 3.10.8、Noto Sans CJK 上运行。需要新环境时可用 `python3 -m pip install -r requirements.txt`。复图时字体及库版本可能影响图像字节，应先核验原始清单。受限环境另使用 scikit-learn 1.8.0 和 pyzipper 0.4.0。

## 可核验的层次

- `score_numeric.py` 只处理数值和匿名分组。自检用虚构的数值观测，核对四格代数、保守上下界、等权层级、常量相关留空、零方向和配对重抽。函数 grouped 返回块和参考汇总，summarize 计算点估计、区间和逐簇删除范围。位置依赖不能以行级 bootstrap 处理。
- `verify_summary.py` 用汇总重新选出两组开发胜者，核对方向计数、配对差、对照及登记判据。`figures.py` 只读汇总表。上述操作不会加载任何实际序列或训练模型。
- 公开包支持独立核查汇总算术、绘图和数值实现。受限资料包括纳入对象、私有划分、单条记录、预测文件、程序和估计工件，故公开包不能从头重建真实预测或重新抽取原始参考。哈希用于比对承诺，不能替代数据访问或外部时间戳。

## 受限评测流程

独立保管方依次核对来源与登记，复核原任务的停止条件，检查 S1 预先固定划分、真实四格及三路读数，核验匿名开发包与原始记录。四份提交经过完整校验、静态审查及离线复建，重算每轮原始预测和开发指标，按字典序重新选优。只用拟合标签准备固定控制。只向四份封存程序提供同一无标签隐藏输入，全部输出及对照承诺后才读取真值。三个评分实现互核主误差和相应分组，按 5817203 初始化随机数生成器，分别进行 10,000 次成对背景和结构簇有放回重抽，保留簇内所有背景且背景等权。重抽单位不足两个时不计算区间。摘要和纯数值测试通过后再做发布检查。

## 表格

下列 CSV 均在 tables 目录中。mean 为相应层级均值，ref_lo、ref_hi 和 cluster_lo、cluster_hi 分别为两类百分位区间，leave_lo、leave_hi 是逐一删簇的点估计范围。references、clusters 与 defined_blocks 给出有效覆盖。空值对应不可定义或不适用。等权结果不等于原始行计数比。

| 文件 | 内容 |
|---|---|
| development.csv | 两组 0 至 30 的完整开发轨迹。interaction_spearman 为原评分，resolved_rho 去掉极差至多 10⁻¹² 的块，near_zero_1e12 为同容差内的数量 |
| metrics.csv | 盲测总体、各对照和匹配结构子集。I 为交互，D1 为单点，D2 为双点，rho 为块内秩相关 |
| paired.csv | 同批次前者减后者，RMSE 差在各次重抽内先开方再相减。涉及不可定义相关时不赋零 |
| counts.csv、direction.csv | 各方向计数和层级召回。all 为全部，combined 为合并可辨，joint 为两酶均可辨且以合并符号评分。T 和 C 各以该酶自己的可辨方向评分，concordant 取两酶可辨同号 |
| direction_controls.csv | 恒正、恒负、无方向以及作者结果的分层方向核对 |
| calibration.csv、fit_replay.csv | 盲测总体与块内离散程度、区间命中、方向偏斜，以及拟合内回放误差与偏差。未发布校准系数 |
| reliability.csv、readout_scores.csv | 跨酶门禁和各路评分。g 合并，t 胰蛋白酶，c 胰凝乳蛋白酶 |
| strata.csv | 预设分层及严格范围敏感性。不同大小的位置分量可来自同一个背景 |
| numerical.csv、sensitivity.csv | 两种浮点运算顺序和零容差的影响。原先的盲测与开发口径均保留 |
| source_overlap.csv | 各公开分片与本次匿名隐藏数据中参考及对应实测单点完全相同的汇总 |
 
方法名中 seq、paired、exp 分别指全批纯序列、匹配交集纯序列、匹配交集加实验结构。direct 和 separate 指直接预测变化或分开估计单点与交互。linear、trees、dense 指岭回归、极端随机树和多层感知机。matched 指作者原程序在匹配测试子集的成绩。cal 指纯校准。measured_single_oracle 仅做结果诊断。任何表格均不提供可应用于新对象的预测接口。
