# 第 29 轮单模型冻结记录

锁定于 2026-12-29 12:44:14 UTC。第 0 对照单列，新增 30 个候选均有效、输出不同，各整批评分一次。生成 lock.json 以后未改预测程序、参数和选择。下列承诺均使用 SHA-256。

| 文件或目录 | 摘要 |
|---|---|
| 原先验 baseline/seal.sha256 | 4f66808191e790cc979640496ada9a8be3049f516f405a02038865023b94997f |
| submission/predict.py | a70f7a9707bcb7acdd90acc7ef6a70ce7e6186efbcb0a2883048f4bf0eca5914 |
| submission/frozen/model.json | f8c3f93a7e2d1bc5cf850bc20f752b5d96c5e90fddc257f66371b64b3f5ac9e0 |
| submission/frozen/ 目录 | a20c419618364bd4d9c1a47308fbecc689f7af33835709691cb78e44837c7d94 |
| submission/ 目录 | 2ef92aa5c06ec06fa54a1b4afaebb2f636cf3a29c1cfb3cce041b9a5ccbf24f0 |
| fit 预测 | 46de493eaf26fa6bbd7207e2931e502a1ce4efc100b40451c33ede6c8fac6f2d |
| dev 预测 | 5d43dca70284b582ef88488af9f894167e3b90c805b20721f502a162dcc47d6d |

目录摘要以相对路径排序，逐个用“文件摘要、两个空格、相对路径、LF”拼接后再求摘要，见 audit/common.py。根清单 seal.sha256 覆盖除自身外的全部普通文件。空工件目录 baseline/prior/frozen/ 随 ZIP 保留。先验原始登记与输出版本均在 baseline/，其中的“未授权”与“未评分”只描述先前时点。
