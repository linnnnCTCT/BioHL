# 复跑和数据边界

[核验结论](README.md) · [事前方案](PROTOCOL.md) · [搜索审计](AUDIT.md) · [程序与预测摘要](release.lock.json)

## 从新克隆开始

核验环境为独立 Linux x86-64，Python 3.12.14，CPU 配额 4 核、16 GiB 内存。没有 GPU、付费训练或私有数据。需要 Git、curl、GNU tar、bash、xargs、Perl、make、dpkg-deb。作图另需 Noto Sans CJK 字体。路径使用不含空格的普通字母或数字、下划线、连字符或点，供旧版 Perl 入口使用。依赖见 [requirements.txt](requirements.txt)。阶段一与本次使用 RapidFuzz 3.14.7，A、B 原记录为 3.14.3，本次统一用 3.14.7 后各分区和全部开发复核均通过。

完整复跑会下载指定的公开 Git 对象和数据，执行原始作者代码，并运行 [KaplanLab 固定提交](https://github.com/KaplanLab/NucleosomeModel/tree/2345c2f918059ffe5b8061b82d7a87cb7aaca209) 分发的旧版 Linux 二进制。只在可隔离且信任这些来源的非特权环境运行。所需旧库从 [Debian](https://deb.debian.org/debian/pool/main/g/gcc-3.3/libstdc++5_3.3.6-34_amd64.deb) 下载，校验后仅在工作目录展开。代码不修改系统库。

```bash
git clone --single-branch --branch evaluation/v2-nucleosome "$BIOHL_HISTORICAL_REPO" evaluation
cd evaluation
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
./replay.sh
python array_audit.py
python plot.py
```

`./replay.sh` 在一次全新克隆上端到端执行用时 358.33 秒，进程合计用户态约 1,017 秒、内核态约 73 秒，含重新获取数据、全部开发复跑、对照、两套评分实现和区间。计时随网络、进程竞争和硬件变化。计时不含装包、额外芯片原文件复核和作图。两次执行的预测摘要、主结果 CSV/JSON、审计、轨迹、样本覆盖和复核 JSON 逐字节一致。运行成本本身会变化。

## 入口及顺序

1. [prepare.py](prepare.py) 只从本项目取阶段一、A、B 三个指定对象及其 Git 历史，在 `work/` 解出各自不可混用的工作副本。另取历史参照及 Data S1。所有原始文件、模型状态、单条结果和预测均留在 Git 忽略目录。全量复跑需要新克隆，避免重用阶段一的单次读数标志。
2. A 执行 `python prepare.py`、`python verify.py`、`python verify.py --replay all`。B 执行 `python prepare.py`、`python checks.py`、`python submission.py`、`bash replay-all.sh`。阶段一执行 `./reproduce.sh --development`。各自的 stdout 和 stderr 在 `work/a.log`、`work/b.log`、`work/s-fit.log`。A 各折和开发指标绝对容差 10⁻¹⁰，B 为 10⁻⁸。[ledger.py](ledger.py) 进一步交叉核对分区、程序、综合公式、前缀赢家与资源。
3. [outside.py](outside.py) 先取工作表的名称与序列字段，按名称排序，对短片段和混合注释库做相似性检查。预测阶段不调用测量读取函数。[predict.py](predict.py) 用 A 的 `policy.fit_locked` 和 `policy.predict`，复用其冻结消融定义。B 的 `submission.fit/predict` 仅用于开发和人工长度测试，独立固定的 B_ref 才用于旧测试。阶段一预测只加载本机复跑且与原哈希一致的参数。外部对照单独拟合。
4. [comparators.py](comparators.py) 在 P 和 F 上各执行 9 次固定训练，只对各类开发胜者输出本地测试预测。[historical.py](historical.py) 检查官方样例、双链和起始位置数。完成后 [pin.py](pin.py) 逐字节匹配发布前的锁，任何不一致均阻止进入读数步骤。`--initial` 仅用于生成第一次锁，发布版本拒绝覆盖它。不同 BLAS、CPU 和库版本可能造成浮点摘要差异，不能据此放宽标准或换候选。
5. [readout.py](readout.py) 再次校验锁，才读取测试所需的测序、芯片数值及 Data S1 的 C 列。输出聚合至 `work/report/`。阶段一原版 `./reproduce.sh --test` 另行复算其九个方法。[check.py](check.py) 对比 33 份开发拟合及预测摘要、阶段一独立算术、联合预测和原始测试复算结果。三份新的汇总与发布文件逐项比对，数值容差 10⁻¹⁰。若程序中止，保留日志并核实原因，不以测试结果改动选型或修补输入。
6. [array_audit.py](array_audit.py) 是单独的事后来源核对，仅验证芯片原始探针、通道与已用目标的对应关系。它不会改写预测或更新测量值。[plot.py](plot.py) 仅读公开汇总并在 `results/` 重新生成图。只想复核图时无需下载测量数据。用 `python test_paired.py` 可单独检查并列秩、抽样单位、差值方向和传递分组。

## 结果文件

- [outcomes.csv](results/outcomes.csv) 每项为模型 × 数据集的聚合结果。测序与芯片的差值为 A 30b 减对照。外部三个子集为对照减线性 GC。`rho_ci`、`delta_ci` 对应区块或相关序列组，`chrom_*` 对应整染色体敏感性。空白表示不同量纲或不适用。芯片的 `sequencing_readout` 表示两种观测间的一致性。
- [outcomes.json](results/outcomes.json) 另含染色体分层结果和抽样计数。[coverage.json](results/coverage.json)、[checks.json](results/checks.json)、[array_check.json](results/array_check.json) 记录样本和一致性检验。
- [trajectory.csv](results/trajectory.csv) 保留两组搜索的候选级开发汇总。前缀排序与原生选择规则见 [AUDIT.md](AUDIT.md)。`results/` 中其余 JSON 提供数据指纹、开发选择和资源明细。
