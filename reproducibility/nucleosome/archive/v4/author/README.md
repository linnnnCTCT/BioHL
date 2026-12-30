# 核小体相对结合倾向 · V4 机制反馈实验

按事前规则，**第 28 轮胜出**。在同一份 1,849 条开发序列上，原 V3 的全局 Spearman ρ 为 0.24089886176085393，冻结规则为 0.38368673392696745，增加 0.14278787216611352。最接近的第 30 轮为 0.38365139783639185，仅差约 0.000035。这是反复使用的开发反馈，独立验证交由保管人。仅对已有 DNA 片段评分。

|开发诊断|00 原版|28 冻结|
|---|---:|---:|
|Pearson r|0.193531|0.337616|
|未校准 RMSE|4.41264|4.92833|
|同 GC 对一致率（49,566 对）|54.717%|54.505%|
|同四种碱基计数并允许反向互补（206 对）|49.515%|49.029%|

**总体升分没有伴随组成内判别能力的提升。** 第 28 轮预测秩和 GC 数的描述性 Pearson 相关为 0.81713，原版约 0.353。机械假设和化学接触可能间接放大了组成信号。配对共用样本且严格匹配数少。开发结果不足以证明哪种作用真实存在，无法判断独立泛化，也不支持把分数解释为绝对结合能、解离常数或体内占据率。实测来自竞争重组的测序富集，开发数据全为 150 nt，147 nt 只做了合成检验。

## 直接调用

只需 [score.py](score.py)，CPython 3.12 标准库，核验版本 3.12.14。输入是一个 147 或 150 nt 的大写 A/C/G/T 字符串。返回有限 float，越高表示相对越易结合。非字符串抛出 TypeError，其他非法输入抛出 ValueError。

```sh
python3 -B -c 'from score import score; print(score(("TACGCTAAGT"*15)[:147]))'
python3 -I -S -B score.py "$(python3 -c 'print("TACGCTAAGT"*15)')"
```

## 复核选择与测试

[实验约束和来源](PROTOCOL.md) · [完整 31 轮轨迹、假说和提交时刻](ROUNDS.md) · [冻结机制与公式](PRIOR.md) · [逐轮完整精度和哈希](selection.json) · [胜出评价器输出](rounds/28/metrics.json)

```sh
sha256sum -c original.sha256
sha256sum -c SHA256SUMS
python3 -B -m unittest -v test_score
python3 -I -S -B check_release.py
python3 -B audit.py --check-frozen --replay-tests
```

最后一条命令需要此独立分支的完整 Git 历史。审计按顺序核对前三个阶段各 31 次的日志、提交与评分哈希，在临时目录重放每版合成测试。遍历原始 JSON 中的 Python 浮点数，只有严格更大才替换当前胜者，完全并列保留较早者。31 个不同版本均获得有效结果。第 03、07、10、13 轮各有一次合成对照失败，保留了失败文件和更正依据。那些失败只需修正对照，首次失败时没有调用开发评价器。合成重放共 583 项通过。额外入口检验见 [release_checks.txt](release_checks.txt)。

冻结的两份文件按字节取自第 28 轮实现提交 `e3470941237c3aa2d137f6e16ac228cf93acf196`，未在选出后合并第 29 或 30 轮的改动。冻结发布提交可由 `git rev-parse HEAD` 获取。对照同轮 manifest 亦可单独核验 `sha256sum -c rounds/28/source.sha256`。

## 保管人按需独立复现开发读数

程序及此历史不含任何开发数据或逐条结果。授权持有者在仓库根目录令 D 为包已解压的私有绝对路径，输出置于仓库之外。先在其所在目录核对原 ZIP 的大小 372387 字节及 [协议](PROTOCOL.md) 所记 SHA-256，核对成员恰为 DEVELOPMENT.md、dev.tsv、evaluate.py、SHA256SUMS。下列命令将核验后复算指定轮，N 可选 0 到 30，默认 28。每次用独立目录，避免覆盖已有私有输出。

```sh
set -eu
: "${D:?set D to the private extracted development directory}"
(cd "$D" && sha256sum -c SHA256SUMS && python3 -B evaluate.py --check)
N=28
OUT=$(mktemp -d "$D/replay.XXXXXXXX")
REV=$(python3 -B -c 'import json,sys;print(json.load(open("selection.json"))["rounds"][int(sys.argv[1])]["commits"]["code"])' "$N")
git show "$REV:score.py" > "$OUT/score.py"
python3 -B "$D/evaluate.py" "$OUT/score.py" --residuals "$OUT/private.tsv" > "$OUT/metrics.json"
cmp "$OUT/metrics.json" "rounds/$(printf '%02d' "$N")/metrics.json"
python3 -B diagnose.py "$D/dev.tsv" "$OUT/private.tsv"
python3 -B compare.py "$D/dev.tsv" "$OUT/private.tsv"
```

两个诊断脚本只作观察。前者给各类结构指标与秩差、预测秩及实测秩的线性相关。后者仅在部分轮次用于检查相同 GC 时各场景不一致的方向。它们没有参与评分器运行、权重选择或参数估计。实验未对其他真实数据运行任何规则。每轮独立的 Git 假说提交先于实现，再提交原样聚合输出和判断。精确的父轮差异可按 [轨迹表](ROUNDS.md) 中记录的两次实现提交取 Git diff。
