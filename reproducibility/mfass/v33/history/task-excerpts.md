# Author task materials · V33

These are verbatim technical excerpts from the first-party task packets. The hashes refer to the complete original files. They establish packet contents, not the text of a live conversation. The role instructions are excerpted before workflow and access directives. No independent author conversation export or standalone skill file was recovered.

## Shared task statement

P00 received V33-prior.zh.md. All three author packets contain the same CONTRACT.zh.md. SHA-256 `300643a2b05a6a4566a7b2d428f3573c2961643edb9568b2d4a76856d794c85d`.

> 这是一项对现有观测的回顾性分类任务。只读取已提供的真实测量记录，预测发生强包含下降的相对可能性。实验观测变化为变异的包含指数减去配对天然参考的包含指数，下降至少 0.50 计为正。评测使用平均精确率 AP，同分在同一阈值计数，分数越大表示更可能为正。不要求概率校准。

> 输入为 UTF-8 TSV。row_id 是仅用于结果对齐的随机代号，不得作为预测特征。wt 和 obs 分别是本次实验已经观测的天然参考和变异配对，均按实验方向存放。pos 是两条记录差异的 0 基位置。left 和 right 是外显子区间的 0 基起点与开区间终点。输入均为已发布的天然单变异观测。

> python predict.py --input INPUT.tsv --output PRED.tsv

> 输出仅允许两列 TSV，表头依次为 row_id 和 score。每个输入代号须恰好出现一次，score 必须是有限实数。

## A · START.zh.md

Original SHA-256 `e652475511b141c7c6a8b3dd23d5da5e265e6c67faf4dc3994d9a8af2d68c0da`.

> 仅使用本包 FIT-labeled.tsv 拟合，可在未标注的 DEV.tsv 上生成提交。

## B · START.zh.md

Original SHA-256 `1dd5bf9f294fc1be46112c3016efd441ce9686bb95d86fe82af77ca3bc7ada4a`.

> 不领取训练表或逐行输入。按接口编写确定性程序，由保管端运行并只返回全体开发汇总。

## C · START.zh.md

Original SHA-256 `2d027c258c069bdad3894568d9123bfa718cbc5e129ce87d45f1e0ca3f2e4fb9`.

> 不领取训练表或开发真值。按接口提交机制程序。由保管端计算获准的分组、对比及误差反馈。
