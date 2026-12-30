# 从参考实验到本研究

参考 [Jiayi Weng 的 Heuristic Learning 文章及附录](https://trinkle23897.github.io/beating-neural-nets/) 和 [公开仓库](https://github.com/Trinkle23897/beating-neural-nets/tree/7ec913583e022b753df5729f08ed1cf0e4cb54c5)。比对了 [初始任务](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/prompts/imagenet/6.3/seed.md)、[修订任务](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/prompts/imagenet/6.3/revised.md)、[原始探索说明](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/prompts/imagenet/6.3/original/explore-policy/SKILL.md)、[修订版](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/prompts/imagenet/6.3/revised/explore-policy/SKILL.md)、[复现指南](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/REPRODUCE.md) 和 [验证程序](https://github.com/Trinkle23897/beating-neural-nets/blob/7ec913583e022b753df5729f08ed1cf0e4cb54c5/verify.py) 的组织方法。只借鉴实验方法，未导入或执行第三方程序。

## 本次任务的操作约定

本次独立云端 Codex 会话按任务定义撰写程序、观察训练和开发反馈、修改下一轮程序。请求的模型配置为 GPT-6.3 Astra（Max）。当前会话没有提供可独立核实的具体型号和推理档位记录，因此不能将本研究用作该型号的经核验性能声明。运行预测器时不调用 LLM。

1. 在查找生物资料、接触实际文件或标签前提交 [zero.py](zero.py) 和 [PRIOR.md](PRIOR.md)。先验依赖已有知识，不能判断这些知识源于文献、预训练或其他材料。冻结后只按指定论文和 GEO 记录核对来源和测量方法。资料检索中搜索引擎亦显示过其他文章的摘要片段，未据其选择规则、引用分数或使用其他实验数据。
2. 记录起点的共同失败和相近成功，提前写下 [六种方案及放弃条件](ideas.md)。同一折开发反馈用于选择，所有拟合、归一化与校准只用训练分区。保留改变决策方式的分箱平滑、删减和失败试验。按每个开发样本的预测秩与标签秩之差除以样本数，绝对值达到 0.25 记为较大误差，辅助记录修复、退步与仍然出错的数量。该阈值不作为最终选择依据。
3. HL 允许统计拟合，零标签规则之外的主候选都使用了标签。主路线未使用神经网络、梯度优化、预训练向量、蒸馏、集成或多输入联合判断。普通统计控制与神经网络控制在 HL 确定后独立拟合，其结果不反馈给主路线。相同训练、开发、测试记录及同一选择指标，每族十个候选。起点、尺度校准与 GC 探针单列。候选数量可比，算力、代理探索成本和结构空间不相同。
4. 最终模型从 [policy.py](policy.py) 的 patch 路径进入。[observations.py](observations.py) 把两条链等价的二、三碱基短词归入 10 和 32 个计数。另取 GC 比例偏离 0.40 的平方、连续 A 或 T 片段中超过 3 的长度之和（每段至多 5）、长度至少 4 的此类片段数、24 和 60 碱基滑窗内 GC 计数的标准差。训练集独立标准化后，求解带固定惩罚的最小二乘线性方程，截距不惩罚。没有拟合生物能量参数。
5. 对照见 [controls.py](controls.py)。普通控制包括短词岭回归、同特征岭回归、核支持向量回归、树提升。神经控制包括共享特征 MLP、短词 MLP 和只输入碱基独热码的卷积网络。卷积网络共享两条链的权重，合并读出。训练使用 AdamW，固定轮数，不按测试集或逐轮开发结果提前停机。
6. 对应版本和分支判断见 [log.md](log.md)。版本链如下。公开的代码、汇总和哈希可重建同样的候选集合及选择过程。从空白重新进行一次开放式代理探索未必会提出同样的候选。

| 步骤 | 本地提交短号 | 可复核内容 |
|---|---|---|
| 零标签 | 8485424 | 仅任务定义和先验 |
| 数据 | 9d9fc4d、94d0c15 | 分组约定、关联检查与切分 |
| 起点 | e946575、dcc4ad9 | 首次回放、六种假设 |
| 第一轮 | ffff24c | 分箱、截断及周期项消融 |
| 第二轮 | dea61b5 | 相邻短词与删除形状特征 |
| 第三轮 | 9e32f5c | 末端、局部变化、秩目标 |
| 第四轮 | 0b2d648 | 去除冗余计数 |
| 对照 | 7f24bdd | 固定两组候选 |
| 测试前冻结 | db2f921 | 参赛者、代码、训练状态与开发集预测摘要 |

## 可迁移的检查

当简化让全体排名略有改善、同时让原先最差子组退步时，先比较两者在该子组的平均秩偏差和组内相关。这两个量可以给出不同判断。再仅恢复少数有训练残差信号的观测量，检查逐例与按来源移除后的变化。第二轮的 bag 对 triples 正好满足这个触发条件。该经验仅供未来任务验证，不能由这一个开发集证明普适性。
