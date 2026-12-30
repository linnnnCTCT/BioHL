# MegaScale 单点替换复核材料

[英文说明和运行示例](README.md) · [主报告](../../results/protein/megascale.md) · [统计表](evaluation/aggregate.csv) · [各轮索引](history/batches.csv)

本目录保存 MS1-v1 终测前选定的原程序、原参数和既有测量记录的预测。仅用于回顾复核。预测值正号表示去稳定化，单位 kcal/mol。原始测量、序列和坐标均由研究者在本地从[锁定的公开来源](frozen/reports/sources.json)重建。

| 版本 | 原程序与参数 | 逐蛋白 Spearman 中位数 | 合并 MAE |
|---|---|---:|---:|
| A28 | [程序](models/A/28/predict.py) · [参数](models/A/28/model.json) | 0.60802 | 0.66871 |
| B28 | [规则与内嵌参数](models/B28/predict.py) | 0.49147 | 0.73710 |
| C26 | [规则与内嵌参数](models/C26/predict.py) | 0.49780 | 0.69285 |

## 从本目录复核

使用 CPython 3.12.14。第一条命令离线运行，只用标准库。后两项复算可分别执行。已有缓存时用 `--source-dir DIR` 替换 `--fetch`。

```sh
python -B reproduce.py verify
python -m pip install -r frozen/requirements.txt
python -B reproduce.py score --fetch
python -B reproduce.py full --fetch
```

- `verify` 校验文件、三组 90 项候选的登记与反馈、原程序和 13 份终评预测。每份含 28,172 个唯一 ID。解压后的 CSV 与原评分器收到的字节完全一致。ID 可由公开 WT 名称与替换标识重建，分数列 ddg 仅为预测。
- `score` 只需两份官方文件，先核对测试输入、标签和成员映射的原始哈希，再用冻结评分器重算 13 项成绩及 18 个主指标配对区间。无训练、推断和重新选优。仓库恢复时用封存来源缓存验证通过，未重新发起网络下载。
- `full` 执行原数据准备程序，生成 FIT、DEV、TEST 三组各四份文件，逐份核验锁定摘要。另查统计表、公开汇编比对和开发包摘要。首次运行写入已忽略的 `.work/full/`，已有目录时停止，避免覆盖。
- 已测替换分别为 215,731、27,328、28,172 条。官方测试原表去除 140 条 WT，剩下 28 个未见 WT，分属 21 个簇。按 WT 名称与替换键保留，不按突变字符串去重。标签为 −float32(ddG_ML)，不额外裁切。主指标先对每个蛋白内并列取平均秩，再对 28 个相关系数取中位数。官方簇配对抽样 10,000 次，种子 31017。

## 可追溯范围

[用户发起任务的原话](history/request.zh.txt)、[原始作者约束](frozen/AUTHOR.md)和[开评前协议](frozen/PROTOCOL.md)保留其当时文字。协议中的“未终测”是历史状态。终评证据见[成绩收据](evaluation/receipts/scores.json)和[配对结果](evaluation/paired.csv)。各组 rounds.zip 为本次重新打包的原始候选代码、预登记、消融记录和 DEV 反馈。另见 [A 评述](history/A/REVIEW.md)、[B 证据](history/B/EVIDENCE.md)及 [C 消融](history/C/ABLATIONS.md)。

各组含初始版共 30 项。A 可以用 FIT 标签统计拟合。B、C 不拟合真实标签，C 额外接收预定义聚合反馈。终版按未舍入 DEV 主指标最高值选择，均无并列。登记假说的增益门槛用于判断科学预期。A28 虽未达到自身的 0.002 预期，仍按原规则入选。A、B 缺少独立精确选优时间，保留当时收据能证明的先后顺序。结构树单列，MLP 的 15 轮预算结束时尚未收敛。

本次新增复核入口、说明、清单、压缩容器及去除内部存储标识的索引。未找到独立自建 Skill 文件或三组完整逐轮对话，没有用推测内容补写。未收录其余候选的拟合参数、逐条 DEV 预测、平台提示或内部标识。原训练程序只作历史存档，未在恢复时执行。数据来源和加工见[署名说明](frozen/NOTICE.md)。
