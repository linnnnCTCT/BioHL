# 证据与复核记录

[返回结果](README.md)

## 公开证据与版本

| 来源 | 核实内容 | 边界 |
|---|---|---|
| Tsuboyama 等，[Nature 2023](https://doi.org/10.1038/s41586-023-06328-6)，[作者数据](https://doi.org/10.5281/zenodo.7844779)，[RosettaCommons 快照](https://huggingface.co/datasets/RosettaCommons/MegaScale/tree/f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508) | V6 用过的实验与公开拆分表，快照标为 CC BY 4.0 | 不分发原始记录，不能据快照日期推断所有论文均用了同一字节版本 |
| Dieckhaus 等，[PNAS 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10861915/) 图 1B、表 1–2、方法，[官方固定版本](https://github.com/Kuhlman-Lab/ThermoMPNN/tree/370f76ec62bd929f7425e311d8df04a0d094990f) | dataset_splits/mega_splits.pkl 的固定及五折参考集合，datasets.py 第 70–72、122–124、161 行，analysis/thermompnn_benchmarking.py 第 74、106、117 行 | 公开程序按数据集累积相关。仓库测试数据文件名不证明含未见样本预测 |
| Li 与 Luo，[Nature Communications](https://pmc.ncbi.nlm.nih.gov/articles/PMC12830971/)，补充表 1、4、6、7，Source Data 的 fig2b,c 与 fig2f，[原版 SPURS 代码](https://github.com/luo-group/SPURS/tree/45cf3d40431f32ee503e2956df08fd3eb0517250) | 逐参考或逐次运行的公开汇总，未使用其他任务数据。勘误 [PMC12992562](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992562/) 涉及图 5 | spurs/datamodules/datasets/megascale.py 第 63–82、125–126、202 行和 megascale_multi.py 第 55–80、122–124、204 行指向同名分组与额外训练过滤。spurs/tasks/stability/megascale.py 第 306–311 行及 spurs/modules/rho.py 第 11–25 行支持数据集级相关口径。未取得实际权重逐项清单 |
| Zhang、Li、He，[GraphESMStable v1](https://doi.org/10.64898/2026.01.08.698524) §3.6、§4.1–4.3、§4.6.1，表 1、4 与图 3 | 预印本索引全文与图注，数值按表述的精度保留 | 未核得绑定版本的独立分组、逐项预测、权重训练名单或图 3 原图像素。未作通用最优方法判断 |
| Dieckhaus 与 Kuhlman，[Protein Science](https://doi.org/10.1002/pro.70003) 表 1、§2.4、§4.4、[图 3 原图](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/8522/11659742/cfdfc592b0d4/PRO-34-e70003-g003.jpg)，[官方仓库](https://github.com/Kuhlman-Lab/ThermoMPNN-D/tree/df9a75aaddb674a7c4c193005031fc0536d325fb) | examples/configs/local.yaml、thermompnn/datasets/v2_datasets.py 第 594–624、666–668、738 行和 benchmark.ipynb 已存输出，单元按零起算 5、9、13 | 示例指向 20230416 发布表与外部分组文件。固定权重不等同于五套折外预测。S2 未核得原表对应行 |
| [ThermoMPNN-D 数据 DOI](https://doi.org/10.5281/zenodo.13345274)，[DataCite 登记](https://api.datacite.org/dois/10.5281/zenodo.13345274) | 归档名为 Double mutant stability data and single mutant structures for ThermoMPNN-D paper，登记许可 CC BY 4.0 | 既往归档访问 HTTP 403，本次未重试或绕过。未读取归档内容，未确认其中是否有逐行预测 |

ThermoMPNN 的 local.yaml、SPURS 原版两条读取路径与 ThermoMPNN-D 示例配置均指向 Tsuboyama2023_Dataset2_Dataset3_20230416.csv 和 mega_splits.pkl。名称一致需与具体归档和运行时输入区分。SPURS 的训练和验证过滤另依赖同源性搜索结果，无法以原分组精确代替。SPURS 补充表 6 将原小结构域基准的结构来源标为 AF2。

公开来源的许可仅及于其各自材料。[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 的来源已署名。本附录为计数、数值重算和解释，未复制论文图、作者表格原文件、序列、个别预测、模型实现或权重。没有向作者发放盲测材料。文献工具的 PMC 辅助脚本缺少依赖，改用期刊公开全文、开放附件和公开仓库核对，不以未取得的文件作证。

## 数据范围与交集算法

1. 原 S1 的安全筛查、突变合法性、重复与误差门禁继续有效。仅用既有的 66 个合格参考与其登记实测做逐项审计。原实验条件为 PBS、pH 7.4、室温约 22 °C，能量换算使用 298 K。合并读数与两路单酶的中心及边际区间均严格处于 (−1,5) kcal/mol，区间宽度至多 0.50，单酶拟合误差在 [0,0.25]。参考去重后至少有三条，参考中位数低于 4.75。任意一格删失、无效或非实测，整循环排除。按同一 DNA 去重，技术测量用中位数，区间取包络并按四格最不利方向传播，不假定各格独立。可辨要求包络不含 0 且绝对交互至少 0.30 kcal/mol。
2. 比对固定快照的文件哈希与原清单。仅解析官方 pickle 分组的字符串和列表，未执行反序列化对象。逐个核对固定分组及五折参考集合。单点固定表必须筛选对应的 split_name，物理文件还含交叉验证中的重复角色。例如测试物理文件有 169,032 行，仅 28,172 条属固定测试。筛查范围外仅作已发布分母的汇总核对，不提取个体评价样本。
3. 对既有合格格逐项回查，要求发布名称、原始突变标注、WT 背景、实测序列及技术记录的 DNA 摘要匹配。沿用原技术去重顺序，不能将不同来源别名重复计入。重新计算各格合并值及 ddG_ML 中位数，最大数值差低于 10⁻¹²。用参考和位置区分位点，用完整的同背景参考、第一单点、第二单点、双点构成四格。交集公开到分组计数为止。
4. [固定交集](tables/fixed_overlap.csv) 的 screened 为全部合格背景，fit、dev、test 为既有登记批次。首列为 V6，第二列为官方单点分组。all_four_verified 指已核验的 V6 四格，不能证明外部模型接收过该四格。两条单点可能跨不同循环复用，distinct_a 和 distinct_b 有交集。exposed 列计入 V6 拟合与开发并集，包含该批自身的记录。参考重合与位置、变体重合单列。[五折交集](tables/fold_overlap.csv) 使用同一逻辑，额外首列为官方单点折号 0–4。
5. 对论文报告的双点规模，仅做按分组的统计对照。要求数值可用，排除插入、删除与 WT，逐步排除重复和未实际改变的名义替换。要求两单点可用时按同一参考和对应已记录标注核对。未补造任何四格。公开数据训练角色表是潜在暴露的上界，未核实过滤、选择、预训练或检查点成员时保留未知。
6. 来源表 ddG_ML 与 V6 都以正值更稳定。ThermoMPNN 与 SPURS 的所查加载路径取负，默认正值去稳定化。ThermoMPNN-D 另有翻转选项，论文图 2d 的符号按正文解释。GraphESMStable §4.6.1 称正值更稳定，未查实底层变换和单位处理细节。原始自由能单位是 kcal/mol。预测和实测同时反号不改变 Spearman、MAE 或 RMSE，单独反号会颠倒相关方向。

## 数值与不确定性

先核对既有预测承诺、程序与输入摘要，复用已封存的 A0、A1、B0、B1 数值，未重跑作者程序。V6 原发布包与主指标均未改变。所有对齐诊断为事后分析。先记录汇总及不确定性方法，再计算各口径。完整与预测加和的诊断是另行记录的追加分析，不参与模型选择。B 组原审计未发现自动拟合，无法排除人工作出的选择具有校准作用。

相关采用并列中秩，不把未定义的常数相关当 0。原分层与原报告逐项核对，参考内中位数与均值基于全部 28 个可计算背景。重复 10,000 次，种子 5817203，同一抽样中保留各方法配对，按参考或预定结构簇有放回抽取，被抽到的整个簇所含背景全部保留，取 2.5% 和 97.5% 分位数。中位数差为两个中位数相减，同时另存逐对差值的中位数。加和诊断的区间针对逐参考相关差的均值，未给合并行级差做独立同分布推断。SPURS 公开汇总的配对区间只有参考重抽。未校正多重比较。所有区间仅作描述。

## 复核命令

在解压后的目录运行以下命令。需要 Python 3 标准库。校验器仅检查公开汇总、承诺和表间算术一致性，不接收单条观测，也不包含预测逻辑。

```sh
cd v6-alignment
sha256sum -c SHA256SUMS
python3 verify.py
```

[文件摘要](tables/source_hashes.csv) 标识了关键输入的版本。原始行、密码、作者包、程序、模型参数、按背景的姓名及单项预测均不随附。无法凭本公开包从零重做私有配对或还原单条预测。保管环境另存完整复核脚本和受限记录。若要建立可信的跨方法比较，必须首先能够核实各折训练、开发与测试成员，取得同一批适用实测的折外输出，并同时满足既定独立性和质量门槛。本次不具备这些条件。
