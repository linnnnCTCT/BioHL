# V4 第一阶段 | 数据保管与评测锁

只供保管人和审计者阅读。独立作者只应拿到私有开发 ZIP、原版规则和先验、任务约束。不要把本仓库、本页、分支或外部验证资料转交作者。本阶段没有运行 V3 或候选规则，没有读取训练或留出的数值标签，没有做留出或外部打分。

[预注册原件](PROTOCOL.md) 先于开发数值提取与交付。只在收到完整冻结记录后进入下一阶段。旧留出做冻结可比复评，Schnepf 的外部实验也属于复用。两项新发现的小规模独立测量都需要跨长度映射，目前没有核实到全新的同口径验证集。

## 交付及核对

- [开发锁](dev.lock.json) 记录源文件、开发 ZIP 每个成员、原始分区、开发匿名 ID 和 UID 的 SHA-256。ZIP 大小 372,387 字节，SHA-256 为 `19026f1bc8b0c3caecb22bf3f32bc649706b38617b8d3a81b5eaefb79b135fc0`。匿名键为 D 加上 ASCII 文本 `nuc-v4-dev/` 和规范序列拼接后的 SHA-256 前 24 个十六进制字符。两种 ID 摘要均按各自键的 ASCII 字典序，每个键后附一个 LF，再对拼接字节计算，不含表头。
- [开发说明](DEVELOPMENT.md) 和 [评价器](evaluate.py) 与 ZIP 内同名文件一致。额外两个成员为仅含 ID、序列、测量的开发表及校验清单。解压后按规范序列独立回联全部 1,849 条开发观测，未发现任何训练或留出样本。独立重建的 ZIP、私有归档和保存后回读的字节完全一致。无须在公开仓库保存开发表。
- [外部输入锁](transport.lock.json) 仅含出处、摘要和数量。每个输入摘要按源表顺序（Schnepf 按名称排序），每个窗口一行，以 ASCII 编码的名称或编号、制表符、序列和 LF 拼接后计算。仅作输入承诺，未产生预测。不同来源各自保留统计单位。

## 保管人复现

从完整仓库检出此分支，须能通过 Git 读取冻结 V3 的提交。可用 `git fetch origin experiment/v3-nucleosome-intuition` 补齐该历史。下列命令在仓库根目录执行。需要 curl、Git、Poppler 的 pdftotext（核验版本 25.03.0）和 CPython 3.12.14。开发评价器只依赖标准库。保管人准备分区时使用 RapidFuzz，SciPy 只用于合成指标对照。脚本拒绝把私有目录设在本仓库内。

```sh
set -eu
umask 077
private=$(mktemp -d)
python3 -m venv "$private/venv"
. "$private/venv/bin/activate"
python3 -m pip install rapidfuzz==3.14.7 scipy==1.17.0 numpy==2.3.5
cd v4/evaluation
python3 -B -m unittest -v test_evaluate.py
python3 -B prepare.py "$private" > "$private/dev.json"
cmp "$private/dev.json" dev.lock.json
python3 -B transport.py "$private" > "$private/transport.json"
cmp "$private/transport.json" transport.lock.json
```

[prepare.py](prepare.py) 直接调用固定的元数据与划分函数。对旧分区和第二套泄漏审计要求逐字节一致。只为开发 UID 读取数值。所有 1,849 个 UID 与 SOFT 核对差异均为零。压缩包使用固定元数据和无压缩存储，日期字段仅用于字节复现。外部下载器不会替换不匹配的文件。

[transport.py](transport.py) 仅读序列字段和表头。GEO 共 26,620 条注释，Schnepf 47 条序列，另有 7 个完整 YNN 片段及 16 个确定周期单元。对新来源的每个 147 nt 窗口做双链精确 40-mer 和直接 Levenshtein 截断搜索，与初筛的独立种子索引结果一致。完整片段的 40-mer 均被这些窗口覆盖。7 个 YNN 均保留、7 组，周期集与 Kaplan 发生 3 个近似冲突，保留 13 个、仅 4 组。两个新来源之间无冲突。707 和 260 是窗口数，不能视为样本量。按 [协议](PROTOCOL.md) 只作跨长度描述性复核。周期测量的末端相位不必然等同于理想重复。区块数量少、非随机选择、重复序列和实验差异均限制推断。

## 外部资料可用性

- [Chen 等 2025](https://doi.org/10.1093/nar/gkaf822) 的补充表 S1 与 S5 可用 YNN 编号对齐。表 S1 是完整 247 bp 序列，竞争重组读出针对整段，文中用于挑选片段的占据图不作标签。
- [Takasuka 与 Stein 2010](https://doi.org/10.1093/nar/gkq279) 的表 1 提供重复单元和竞争倍数。按事先规定的全部相位作近似，排除随机混合物。两项研究均查过本阶段开始时的公开项目引用和可见提交记录，未找到此前在本项目中用作评测的证据。不能排除未记录的使用。
- [Schnepf 等 2020](https://doi.org/10.1016/j.isci.2020.100824) 的可复用原生 147 nt 数据有 37 条。没有把别的实验的体内占据、MNase 图谱、转录因子结合或计算值改作亲和力测量。
- [Morozov 等 2009](https://doi.org/10.1093/nar/gkp475) 确有少量原生长度实测自由能。此次未核实到表 1 所列全部可用构建体对应的完整、可无歧义回联的序列表，未将模型预测列、推测的侧翼或配图数字用于评测。
