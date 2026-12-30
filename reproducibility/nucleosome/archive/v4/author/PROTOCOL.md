# 核小体机制实验 V4

限定为已给定双链 DNA 片段的相对结合倾向评分。仅用 CPU 和 CPython 标准库。从空目录建立独立历史，冻结前无远端。来源限于 linnnnCTCT/biology-heuristic-learning 的 986f89de3d9ca42b3f851f198e1b3052d94e479f 上 score.py、PRIOR.md、test_score.py 三个指定文件，逐文件通过 GitHub 接口取原字节，核对 Git blob 和指定的 score.py 摘要。只读备份在 original/，见 original.sha256。

唯一实验反馈为保管人的开发包 nucleosome-v4-dev-only.zip v0，372387 字节，SHA-256 为 19026f1bc8b0c3caecb22bf3f32bc649706b38617b8d3a81b5eaefb79b135fc0。仓库外私有目录取件，验证 ZIP 摘要、成员名、CRC 和 SHA256SUMS，读 DEVELOPMENT.md、评价器及帮助，运行 python3 -B evaluate.py --check。表及匿名 ID 的摘要见 rounds/00/cohort.json。没有其他实验数据。每轮只把合规的聚合诊断带入 Git，逐条残差私下存放。

0 轮先复现 V3。之后最多 30 次尝试，包括失效及撤回的尝试。每轮按顺序独立提交假说、实现和合成测试、结果与判断。Git 的提交时间为时间线，轮次目录名为两位十进制。Git 线性保留每次实现，机制父轮可以更早。所有数值先验预先指定，禁止训练、校准、拟合、经验权重或阈值搜索、组成或词频直接打分、样本例外、其他模型调用和外查。反馈用于质疑解释及整套候选取舍。仅按锁定评价器的未舍入全局 Spearman 由高到低选择有效版本，完全相同取较早者，包含原版。其余指标不能改变选择。开发反馈反复使用，不能用于声称独立泛化、实验证明机制或测定能量。

每次在仓库根目录运行 python3 -B -m unittest -v test_score，通过后固定代码哈希并提交。D 表示外部私有目录，NN 需替换为相应轮次。一次正式运行如下。

```sh
(cd "$D" && sha256sum -c SHA256SUMS)
python3 -B "$D/evaluate.py" "$PWD/score.py" --residuals "$D/private_roundNN.tsv" > rounds/NN/metrics.json
```
