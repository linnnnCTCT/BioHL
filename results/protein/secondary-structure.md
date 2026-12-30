# Plant proteins · Three-state secondary structure prediction

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

We assign each residue to helix, strand or coil using the amino acid sequence. Q3 is the fraction of residues assigned the correct state. We compute Q3 per chain, then average across chains with equal weight.

Homology groups separated 80 training, 22 development and 28 test chains. The full test contains 7,942 scored residues from 18 groups. The last complete checkpoint was used under the original protocol after the next submission failed to produce a complete receipt.

| Method | Mean Q3 on 28 chains ↑ | Prespecified nine-chain subset ↑ |
|---|---:|---:|
| Residue identity alone | 50.44% | — |
| Initial structure rules | 62.76% | 60.96% |
| Revised structure rules | 62.00% | 60.89% |
| Logistic regression | 63.01% | — |
| CNN, three seeds | 64.80% | 63.30% |
| Direct language model answer | — | 67.29% |

The initial rules used no task labels. They gained 12.32 percentage points over residue identity alone (95% interval 9.75 to 14.65). Revisions reduced Q3 by 0.76 points [−2.21, +0.98] with resampling by homology group. Development data supported 12 of 15 local directional hypotheses. Those improvements did not transfer to whole-chain Q3.

The language model answered directly only for the nine-chain subset. It gained 6.33 points over the initial rules [−2.27, +17.72]. The archived aggregate report does not include the chain-to-group mapping.

**Sources.** [Original evaluation](../../reproducibility/secondary-structure/archive/v14/README.md) · [Source entry](../../data/sources.tsv) `structure_report`

## 中文解读

初版结构规则没有使用任务标签，逐链平均 Q3 比只看残基种类的对照高 12.32 个百分点。修订后，15 个局部假设中有 12 个得到开发集支持，整条链的 Q3 却低了 0.76 个百分点。语言模型直接作答只测过预选的九条链。
