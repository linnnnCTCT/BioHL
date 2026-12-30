# 如何复核 V4 的独立评测

[报告](REPORT.md) · [预注册](PROTOCOL.md) · [数据出处与分区](README.md) · [合规审计](REVIEW.md) · [校验清单](SHA256SUMS)

保管人已在原工作目录按阶段顺序执行一次。主结果固定后，仅核对已有的私有记录并做汇总分析。下面的 `--fresh` 入口把各阶段串联起来供第三方独立复现。它需要一个从未创建的新目录。不要用它覆盖既有运行，也不要把旧目录中的文件转交给作者。`--verify-only` 只核对已有运行，既不调用冻结规则打分，也不重新从原始文件提取评测目标。

## 检出和环境

需要带历史的完整 Git 仓库。两份评分器来自独立提交，不能用默认分支的文件代替。示例从新目录开始，实际归档时可按报告所在的完整 Git 提交检出。脚本不替用户安装软件、推送 Git 或上传数据。

```bash
set -eu
umask 077
git clone --branch evaluation/v4-nucleosome-mechanism "$BIOHL_HISTORICAL_REPO"
cd biology-heuristic-learning
git fetch origin experiment/v3-nucleosome-intuition experiment/v4-nucleosome-mechanism
git cat-file -e 986f89de3d9ca42b3f851f198e1b3052d94e479f:score.py
git cat-file -e 8e8a2a6e786017b51445eb8b1a049d8e8ef8e11e:score.py
cd v4/evaluation
sha256sum --check SHA256SUMS
runbase=$(mktemp -d)
python3 -m venv "$runbase/env"
. "$runbase/env/bin/activate"
python3 -m pip install -r requirements.txt
bash reproduce.sh --fresh "$runbase/replay"
```

实测环境为 Linux x86-64、CPython 3.12.14、Git、Bash、GNU coreutils、curl、Poppler pdftotext 25.03.0。直接依赖版本见 [requirements.txt](requirements.txt)。仅使用 CPU，开发重放与留出评分分别最多 4 个并行任务。BLAS 与 OpenMP 线程数固定为 1。原开发评价器将解释器版本写入输出，版本差异或浮点数学库差异可能导致逐字节比对失败。PDF 行布局、上游文件替换也可能触发校验失败，应保留原始报错和已生成记录，不要改锁、替换样本或改方向。

## 执行顺序和核对

1. [入口脚本](reproduce.sh) 先核对本目录公开文件的 SHA-256，再运行 [6 项开发评价器检查](test_evaluate.py)和 [7 项配对检查](test_paired.py)。第一阶段原件由 Git 再核对。脚本拒绝仓库内的私有目录。
2. [prepare.py](prepare.py) 获取 GEO 文件，重建并审计分区，只提取开发集数值，生成私有 ZIP。[transport.py](transport.py) 获取三组补充文件，核对外部序列、分组和排重。产物与 [dev.lock.json](dev.lock.json) 和 [transport.lock.json](transport.lock.json) 逐字节相符后继续。来源、许可与使用限制见[预注册](PROTOCOL.md)。
3. [replay_dev.py](replay_dev.py) 读取唯一作者冻结提交及完整历史，逐轮检查源码与合成检验，调用开发包中的真实入口并重放反馈诊断。结果须与 [author.lock.json](author.lock.json) 一致。人工合规判断依据见 [REVIEW.md](REVIEW.md)，自动检查不能替代对计划及差异的逐轮审阅。
4. [freeze_predictions.py](freeze_predictions.py) 先调用 [check_failures.py](check_failures.py) 重现保存的四次旧断言失败。随后在私有目录记录输入证据，对两份冻结评分器生成有序预测。输入按每条窗口序列加 LF 摘要，预测按无表头的小端 IEEE 754 binary64 字节摘要。跨长度按最大值平移后取指数均值的对数。窗口和原片段预测分别核验，包括原生子集掩码。须与 [预测锁](predictions.lock.json) 完全相同。
5. [release_once.py](release_once.py) 校验预测锁提交、源码、输入和每个私有向量，再以排他方式创建 `phase2/opened.json`。四个来源的测量按锁定映射各提取一次。每个来源的数值以相同的 binary64 约定摘要。提取失败会写入回执，复现入口在与[原回执](release.json)不符时停止。原运行无失败。原始容器可能同时含标签和序列，不宣称原料文件物理隔离。
6. [paired_results.py](paired_results.py) 只用通过校验的向量和来源元数据，重算所有[预注册统计](primary.json)，包括共享区块抽样、整染色体枚举、匹配对权重和留一范围。通过逐字节核对后，[exploratory.py](exploratory.py) 核对主结果提交和历史来源摘要，计算[事后分解](exploratory.json)。这些步骤都不调用候选规则。
7. [verify_results.py](verify_results.py) 比较七份私有记录与公开副本，复核提交顺序、开发赢家、所有窗口和聚合预测摘要及测量摘要。再用 SciPy 独立核对六个端点、每条染色体、逐条留一、辅助指标，另用计数向量筛选组成匹配及标准化秩的总体协方差复核分解。脚本也核对所有重采样区间的有效性，以及主结果与事后分析共用的总体差值区间。仅 `--fresh` 重算整套区间。

完成后可再次运行下列命令。`--verify-only` 使用已有目录内的来源文件核对序列和摘要，不需要重新选择或重新释放测量。绘图仅依赖公开聚合 JSON，字体使用 `/usr/share/fonts/opentype/noto/` 中的 NotoSansCJK-Regular.ttc 和 NotoSansCJK-Bold.ttc。字体及渲染库版本可能影响 PNG 字节，建议在临时目录重画，避免覆盖原件。

```bash
bash reproduce.sh --verify-only "$runbase/replay"
mkdir "$runbase/plots"
cp figures.py author.lock.json primary.json exploratory.json "$runbase/plots/"
python3 -B "$runbase/plots/figures.py"
```

公开的 [开发轨迹](development.png)、[端点对比](validation.png) 和 [组成分解](composition.png) 未使用逐条记录。私有目录含实验原始文件、开发包、样本键、序列、预测和读出。仅限获授权的研究与复现，不要提交、公开、传给作者或当作可再分发资料。
