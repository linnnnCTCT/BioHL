# 只读输入和固定提交接口

全部表为 UTF-8 CSV，首行为列名，换行使用 LF。data/fit.csv 和 data/dev.csv 采用相同结构。每个背景的参考序列可以重复。位置从 1 起算。

| 字段 | 解释 |
|---|---|
| uid | 记录标识，字符串 |
| background | 参考标识，字符串 |
| reference_seq | 既有参考序列 |
| observed_seq | 实测变体序列 |
| pos1, pos2 | 按升序排列的位置。单点的 pos2 为空 |
| single1, single2 | 双点对应同批中两条实测单点的 uid。单点留空 |
| ph, temperature_K | 条件与能量换算温度 |

example.csv 只用非生物占位符说明格式，不参加运行。数据行已确定，禁止枚举额外替换。独立行预测可以自行计算，共用的中间结果只能来自允许的输入信息。

最终入口为 Python 3 程序 predict.py。保管方在只读工件目录下执行预测，传入当前整批输入、只读工件目录和单独的可写输出文件。

```bash
python3 predict.py --input data/dev.csv --artifacts frozen --output predictions.csv
```

输出只有 uid,ddg_pred 两列。每个输入标识恰好对应一个有限实数，单位 kcal/mol，建议完整浮点精度。不得读任何实测标签文件或查表输出。工件无需参数时保留空目录。保留独立的工件构建命令，说明获准的输入、版本与资源用量。最终须能用同一工件重放拟合集和任意保管方指定的整批实测输入。程序不能依赖具体目录层级、预先知道的批次或标识。

获授权后反馈为 feedback/fit.csv 和 feedback/dev.csv。字段为 uid,ddg,ddg_low,ddg_high,interaction_low,interaction_high。最后两列只在双点行有值，为同一参考只出现一次的四格差传播包络。所有界均按最不利方向传播。它们只覆盖部分测量不确定性，不能视为联合置信保证或独立标准差。禁止用反馈直接查表预测。

完整开发评分工具仅在已取得开发反馈授权、已登记当轮并生成整批预测后使用。每次有效开发评分都必须计数。

```bash
python3 evaluate.py --input data/dev.csv --feedback feedback/dev.csv --predictions predictions.csv
```

每轮登记文件至少包含候选序号、时间、代码及工件哈希、此前证据、事前假说与判据、拟合小试、完整开发原始预测路径、结果、资源、下一步决策。最终提交中把审计记录和冻结推理目录分开。
