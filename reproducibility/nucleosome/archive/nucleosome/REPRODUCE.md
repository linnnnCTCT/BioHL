# 复现与独立核验

平台为 Linux x86-64，Python 3.12，Bash 和 curl。CPU 即可。下面命令从当前分支的干净目录运行。仅使用自己本次运行生成的 local 文件，切勿加载外部提供的 pickle。若只是复算汇总之间的关系，不需下载安装任何包或数据。

```bash
python3 verify.py
```

该入口核对公开文件哈希、冻结清单、样本量和配对差。完整的逐行复算需要从 GEO 重新取数据并本地拟合。

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
./reproduce.sh --development
./reproduce.sh --test
```

可在新目录用 `./reproduce.sh --all` 合并后两步。开发流程依次执行 8 组单元测试、下载和校验数据、按整条染色体划分、独立排查近重复、依历史顺序重训全部 33 个预测器、独立复算开发指标、核对入选名单并冻结本地模型。用同一环境在相同数据上重训时，时长和状态文件哈希可能因软件版本、平台或序列化而变化。重放检查的是指标（逐项绝对误差小于 1e-5）和同一组获选者，冻结文件仍会逐项校验本地参数是否被改动。若原始数据改变、哈希不符或开发选型不一致，流程会在测试前退出。

测试入口要求已有冻结记录。它核验文件，生成全部参赛者的预测矩阵，随后创建独占锁，读取测试观测一次，完成全部模型、分染色体分析、2,000 次配对重抽样和独立复算。不要在同一工作目录重复运行测试。重新训练与重测只用于独立复现既有方案，已经公开的测试成绩不能用作新的开发反馈。

## 逐步检查

```bash
./run -m unittest -v
./run probe.py zero gc
./run probe.py compact pairs triples bag
./run probe.py bag edge patch ranks
./run screen.py
./run verify.py --dev
./run verify.py --local
./run summaries.py
```

探针依赖开发阶段本地记录。`--local` 读取已经生成的预测与观测，不重新推理或访问原始测试文件。最后一项从公开汇总表画图和生成 CSV，可跳过。对外公开的完整数据来源及文件形式见 [DATA.md](DATA.md)。

| 路径 | 含义 |
|---|---|
| [results/split.json](results/split.json)、[results/leakage.json](results/leakage.json) | 三个规范化分区的 SHA-256、样本与块数、独立查重 |
| [results/development.csv](results/development.csv)、[JSON](results/development.json) | 每轮四项指标、实际拟合量、对同批样本的改对改错、耗时、内存、预测及状态哈希 |
| [results/freeze.json](results/freeze.json) | 模型、推理代码与评估程序的冻结摘要，重抽样种子 |
| [results/test.csv](results/test.csv)、[JSON](results/test.json) | 所有锁定测试模型、区间、配对差和分染色体点估计 |
| [results/independent.json](results/independent.json) | 独立排序及标量运算的最大差异 |
| [results/environment.json](results/environment.json) | 软件与硬件、随机种子、计量口径和重放结果 |
| local/runs/各候选目录 | 本地模型 fit.pkl、开发集逐条预测 dev.npy、运行记录 result.json |
| local/joint_predictions.npy、local/joint_target.npy | 本地一次性联合预测和复算数据，列顺序见 freeze.json 的 contestants |

`run` 默认使用 .venv/bin/python、固定 PYTHONHASHSEED=0 并把数值库限制在单线程，每个候选用单独进程，控制组最多四个进程并行。若使用等效 Python 解释器，可设置 PYTHON 指向其可执行文件。数据处理与评估开销计入单独的完整重放或联合评估时间。结果中的 fitted 是部署时标签拟合的系数或表项数，不能跨算法直接当作有效自由度。尺度、核支持向量、树分裂、神经网络缓冲和训练中额外校准量另列。所有模型只接收序列，批量执行代码与相同参数的单条执行在开发集抽样复核。
