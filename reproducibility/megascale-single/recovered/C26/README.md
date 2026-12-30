# MS1-v1 · C 组 HL · 序列主轨最终冻结

**最终版本为 C26。** 第九批的源码、内嵌参数、预登记和原 DEV 预测逐字节保留在根目录。30 个候选均收到主试对同一 DEV 的固定反馈。C26 在 31 个蛋白上的 Spearman 中位数为 0.5270528136448831，唯一最高。第二名 C28 低 0.003373。C29 的汇总 MAE 最低，主指标排第 11。事前规则只在主指标精确相同时比较汇总 MAE，再按较早提交排序，本次无需破同分。

本包只用于回顾既有实测单点替换的折叠稳定性变化。没有终评、第三方模型、拟合标签、自动参数搜索、人工分数校准或新增候选。仅使用本组授权的 DEV 输入及聚合反馈。没有读取 FIT、留出数据、其他组材料或外部资料。来源和署名见 [NOTICE.md](NOTICE.md)。

## 主试固定 DEV 结果

27,328 个记录，31 个蛋白，18 个簇。所有候选的每蛋白 Spearman 均有定义，并列按平均秩。下表 MAE、RMSE 单位均为 kcal/mol。除最左两项相关系数外，其余指标按所有记录汇总。

|版本|蛋白 ρ 中位数|蛋白 ρ 均值|MAE|RMSE|Pearson|Spearman|
|---|---:|---:|---:|---:|---:|---:|
|C00 初始先验|0.467653|0.472997|0.738763|0.991266|0.531503|0.459487|
|C26 最终冻结|0.527053|0.505480|0.597317|0.780209|0.542978|0.495656|
|C26 减 C00|+0.059400|+0.032483|−0.141446|−0.211057|+0.011475|+0.036169|

C26 相对直接对照 C18 的中位数提高 0.005682，均值却下降 0.000732。同一 DEV 经过多轮选择，不能据此推断有多少蛋白改善、统计显著性或留出集表现。末批局部对照与总体排序分化，见 [消融复核](ABLATIONS.md)。

## 单文件入口

参考环境为 Linux x86_64 上的 CPython 3.12.14，仅用标准库。依赖声明见 [requirements.txt](requirements.txt)。所有表和常数都在 [predict.py](predict.py) 内。无需安装、连接网络、读取其他候选、预测表或反馈文件。若在空目录复现，把相应单个 predict.py 与评测方提供的 DEV.csv 放在同一目录，执行

```sh
python predict.py --input DEV.csv --output pred.csv
```

在原包根目录核验时，以下命令可避免覆盖封存的 pred.csv。输入路径按主试存放位置指定。第二个脚本仅用于核验 C00 参照。

```sh
sha256sum --check SHA256SUMS
python predict.py --input DEV.csv --output C26_replay.csv
cmp C26_replay.csv pred.csv
python C00/predict.py --input DEV.csv --output C00_replay.csv
cmp C00_replay.csv C00/pred.csv
```

输入为 UTF-8，字段为 `id,protein_id,cluster_id,wt_seq,mut_seq,pos,wt,mut`。pos 从 1 起算。脚本核对两条给定序列只有指定位置不同。缓存仅按野生型序列和位置，id 仅作输出对齐，蛋白号、簇号、其他观测和输入顺序均不作特征。输出精确表头为 `id,ddg`，正值代表去稳定化，负值代表稳定化，无裁切。原始输入和逐行标签均不随包提供。

## 文件索引

- 根目录的 `predict.py`、`pred.csv`、`PREREG.md` 与 `PRESEAL.sha256` 对应 C26。PRESEAL 是首次推断前的源码和预登记摘要。参数含义与规则见 [METHOD.md](METHOD.md)。
- [C00](C00/) 保留首次独立先验包的全部文件，包括原推断代码、预测、规则、收据、冻结清单。收据中的状态与相对路径反映当时工作区。
- [FREEZE.json](FREEZE.json) 记录本次选择、来源、环境和核验结果。`SHA256SUMS` 覆盖本包除自身以外的每个文件。历史时间为工作区 UTC，未经独立时间戳服务认证。
- [history/trajectory.csv](history/trajectory.csv) 按原提交顺序列出全部 30 项的精确分数、全程名次及各批结束时的领先者。`primary` 是逐蛋白 Spearman 中位数。`pooled`、`protein_mean`、`protein_median` 分别为按记录汇总、蛋白等权均值与中位数。
- [history/origins.csv](history/origins.csv) 列出全部候选的预登记相对路径及原源码、原预测、预登记、预封存清单的 SHA-256。除 C00 和 C26，其他 28 项保留预登记和历史摘要。其原脚本及预测仍在对应的历史提交包内。
- [history/batches.csv](history/batches.csv) 列出独立先验和后续十批的原包、反馈、封存提交及清单摘要。批次 0 含 1 项，批次 1 至 9 各含 3 项，批次 10 含 2 项。
- [history/classes.csv](history/classes.csv) 与 [history/matched.csv](history/matched.csv) 分别列出 30 × 25 个类别与 30 × 7 个匹配对照的聚合统计。解释和局限见 [ABLATIONS.md](ABLATIONS.md)。
