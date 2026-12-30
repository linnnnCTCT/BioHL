# MFASS-LOCO-R1 · A 组私有冻结包

**唯一提交为26号**。选择依据为所有6,540条 DEV 记录的双向平均分，在 sklearn.metrics.average_precision_score 中固定 pos_label=1。按未舍入值最大者获胜，精确相同取先完成者。开发 AP 为 **0.32355945931432056**。开发集反复用于选择，这个数字不能当成独立终测结果。

|项目|内容|
|---|---|
|协议|A组非神经统计学习，仅限已测人类历史观察|
|启动与验收|主试授权后，指名唯一开发包，先校验外层 SHA256，空目录解包，再运行原包 verify.py|
|训练与选择|FIT 13,848条，12组，518个阳性。DEV 6,540条，6组，286个阳性；两者分组不相交|
|方法|FIT参考背景软定位、局部组成与短词对照、按组交叉拟合的稀疏差分、正则逻辑回归和浅树|
|状态|已锁定，清洁进程独立重估通过，未自行终测。评测者标准向量读出未运行|
|环境|Linux x86_64，CPython 3.12.14，CPU，完整非标准库版本见 requirements.txt|
|入口|entry.py 的 fit、score、features；定义、估计流程及列族见 METHOD.md|

## 离线重估

在已具备所列依赖的离线环境中将包解至一个新目录，从该目录执行以下步骤。将 DEV_DIR 指向已获授权的原 A 开发包的解包目录。归档中没有开发数据、训练权重、单行案例或预测。无需联网，也不需要任何其他项目或包外模型。

```bash
sha256sum -c SHA256SUMS
DEV_DIR=/path/to/verified-A
python3 "$DEV_DIR/verify.py"
PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=261100241 python3 reproduce.py "$DEV_DIR"
PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=261100241 python3 check_contract.py "$DEV_DIR"
```

使用普通解释器并保持断言启用。脚本会在导入数值库前限制到单线程。reproduce.py 只接受原开发包的两个指定文件摘要，在清洁进程重建训练状态，核对选择规则、源码和台账 SHA256、全精度 AP、按行均分转为小端 float64 后的 SHA256，并检查输入次序与分批一致性。不同 CPU/BLAS 环境可能产生末位浮点差异，若摘要不符应分别核查版本和 AP，不可重选。check_contract.py 额外仅用 FIT 检查只读输入、不同样本数和重新编号的分组。

## 结果分列

|输出|开发端结果|状态|
|---|---:|---|
|26号原生双向均分 AP|0.32355945931432056|清洁目录全量重估的 AP 和分数摘要均相同|
|381列固定表示的标准读出|—|只交付无状态向量，由保管者另行评测|
|独立终测|—|开发端未执行|

## 审计索引

- LOCK.json 固定输入、选择规则、台账、胜者源文件和均分摘要。ledger.csv 以执行顺序记录全部30项。按 round-trip 浮点精度保存 AP，建议用文本或 Python csv 读取。source_sha256 对应当时完整候选源字节，score_digest 仅为摘要。
- audit/registrations.json 记录每批执行前的五个方案与代码哈希。audit/diagnostics.json 和 LAB_NOTES.md 记录六批领先者的聚合失误和后续决策。audit/resources.csv 记录各次计算，audit/replay.json 与 audit/contract.json 为独立核验输出。audit/input.json 记录输入来源与验收。仅提交胜者源码。
- SHA256SUMS 覆盖本包除清单自身外的每个文件。外部归档 SHA256 同时覆盖清单。聚合摘要另存，未公开发布。

只按指名 ID 正常读取输入。采用独立上下文与独立工作目录的程序性隔离，工具未提供附件级权限限制，无法声称绝对技术隔离。未读取其他文件库项目、对话、原始基准、外部标签、外部模型或封存信息，未向外部服务发送记录。未查询外部文献或引入外部资料。不得用于未测记录、序列设计、临床推荐或生物干预。
