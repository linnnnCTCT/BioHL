# MS1-v1 主试私有复核包

先打开 MS1_v1_TEST_report_zh.html 即可离线查看结果。可切换按簇或按蛋白抽样的配对差图。另有相同文字和数据的 Markdown 版本。所有表均为 UTF-8，统计值保留浮点输出精度。

## 文件说明

- aggregate.csv 含 13 个固定版本的汇总成绩。primary 是逐蛋白 Spearman 中位数。pooled 按所有测量合并，protein_mean 和 protein_median 先逐蛋白计算再等权汇总。常数模型的无定义相关系数留空。
- intervals.csv 给出单模型区间。paired.csv 给出 18 组对照、5 种统计量、2 种抽样单位的 180 条配对差。差值为 first 减 second。official_cluster 为主分析，protein_sensitivity 为敏感性分析。误差和误差差值的单位为 kcal/mol。
- literature.csv 仅列历史论文汇总。与实测同样本对照分开。
- audit_log.json 记录阶段顺序、推断读写范围、13 份 CSV 完整性及独立核对。recompute_manifest.json 含程序版本、文件摘要、选优依据、环境和重采样参数。文件名都有 MS1_v1_TEST_ 前缀。
- records 子目录保留选优锁、DEV 复现回执、预测封存摘要、评分开始标记、原始汇总结果和配对区间日志。记录中的时间来自工作区时钟。文件中提及的受限路径均仅作哈希核对。
- NOTICE.md 为原始数据署名及修改说明。研究范围限于已测记录的回顾性评估。

## 核验顺序

1. 通过主试独立收到的外层 SHA-256 验证 ZIP。解压后以 Python 3.12 运行 python -I -S -B final_offline_check.py。脚本只读取包内的汇总文件，在本地复核清单、13 项成绩、180 个配对差及 118 个单模型区间。无需联网和其他依赖。也可直接用 sha256sum -c SHA256SUMS 核验包内文件。
2. 原始评分复现限保管环境。按清单核对原 TEST.csv、TEST_labels.csv、所有评分 CSV 的字节摘要，按 id 一一对齐。固定 scorer.py 的 TEST / overall 口径为 28 个蛋白内平均秩 Spearman 的等权中位数。合并指标对 28,172 条测量计算。不能删除有并列的行或常数对照。
3. 逐蛋白顺序按内部 protein_id 升序，聚类按 cluster_id 升序。NumPy default_rng(31017) 一次抽取 10,000 × 21 个区间 [0,21) 的整数，按每次抽中的簇带入其全部蛋白。同一轮各模型使用相同索引。每轮计算各模型统计量再相减，按 linear 方法取 2.5% 与 97.5% 分位数。敏感性分析用相同种子重新初始化并抽取 10,000 × 28 个蛋白索引。历史点值和不同模态不做配对推断。
4. 包内校验不需要打开原留出集。此包无序列、坐标、逐行标签或预测。不要将报告或日志转发给作者。评测已完成，未授权用 TEST 调整模型或重新选优。
