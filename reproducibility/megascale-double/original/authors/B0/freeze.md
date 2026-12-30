# 第 0 对照封存

封存记录创建于 2026-12-29T12:30:59Z（云端运行机 UTC）。

本轮是独立、无标签、只使用已授权既有测量记录的先验。完整输出仅限该用途。指定包 S1-author-zero.zip 经校验为 1,223,370 字节，SHA-256 为 `8d57e5b2936e6e22092125eef8b20a5871a3ff33d7e6071b3c9ae8162c2721d7`。输入包未收入交付件。格式占位表不参与分析。下表只列已读原件校验值。

| 原件 | SHA-256 |
|---|---|
| task.md | `fa17e08f2a62b083910eff9efb7267ede7129e142d3ccfa26bea5ff4fbabd64d` |
| API.md | `6193de777cf6b97a9cdc18770b584133e184f1e4cec7a34e9f0c2275408b60c9` |
| explore-policy/SKILL.md | `f154012f7b5fdba18fc1f7c7a23f68ea8207e712cd65990f70ee7804200fa5a1` |
| evaluate.py | `63da24653fe2446a4ceb88a7d1dcb5b28c6beb537a7c91544dec7000df34407e` |
| data/fit.csv | `4956e3bb8cb3414885deb9e5e74829f2e083820bfdf11a8cedf87de7b96b989c` |
| data/dev.csv | `58e45c07617feb7d01fd32e0a906f26fa5f0dfe91bd4c6f4514920008905a517` |

## 版本顺序

1. 2026-12-29T12:22:05Z 首次提交七种候选机制。原始 ideas.md SHA-256 为 `d964505bd8f74f578b8b17ccb5b743d3b6c13fe9e0a3a7a57ddd181a3d0d9802`，本地提交 `f33d21d1a7cff8d35d17da8c6326d7742fbd2d07`。该原文从未覆盖。
2. 2026-12-29T12:23:29Z 固定唯一的推理程序与空工件构建，提交 `06622992e458abc85c378e0cc6277079d927942e`。predict.py SHA-256 为 `800fda7ec4f839e15d8f84c0fb95edcd7db99c8e5cf37838025152d7d946c83a`。两批首次计算开始于 12:23:35Z，其后推理代码未变。
3. 2026-12-29T12:26:28Z 固定验证工具和原始无标识记录，提交 `99d2e8a85b7bedd5465fbc57eb781330ac3172d0`，随后用相同推理程序和新空工件重放整批。Git 元数据不随包发送。各文件精确字节由 seal.sha256 约束。

## 私有产物的校验值

每个 D 文件均为全精度可回读的两列预测。每个 I 文件只含连接和由三条预测 D 相减得到的 I。下表路径相对专属工作区的 private/original 目录。private/reproduction 中的同名文件均已独立重放并逐字节比较。逐条输出、输入和映射未放入本代码包。

| 文件 | 数据行 | SHA-256 |
|---|---:|---|
| fit.csv | 17,714 | `f6d136c05939e9eadbb5cbd7709df83481294edeaa08c4fe9420e7c6da3b59ce` |
| dev.csv | 12,299 | `4a59c2dcd727160c4835962780359baae1399d495298ad46e530faa8c0102e8b` |
| fit.mapping.csv | 10,173 | `6470b7cbe23793061b55fb0ce223ee22edf869bd65b359f2ff24b38b097eb1e9` |
| dev.mapping.csv | 11,110 | `4a96972eb681f022a3913f73d21634d9299e6591bbdd37f77e6f3ab739bbc6ed` |

## 停止点

对照先验没有标签，不能据此宣称真实 I MAE 或其他开发表现。已获授权的运行到此结束。按本次专门委托，第 0 对照不计入后续 30 个新候选，目前计数为 0/30。预算连续计入本轮计算。下一阶段必须有明确的反馈授权，不自行查找或读取反馈。
