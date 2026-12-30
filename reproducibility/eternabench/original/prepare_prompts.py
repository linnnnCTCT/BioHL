from custody import P,O,dump,h
import json
def make():
    rows=(P/'d_panel.json').read_bytes()
    assert h(rows)==json.loads((O/'allocation.json').read_bytes())['packet_sha256']
    common="""任务限于已测量、非功能性的短合成 RNA 模型构建体，所有输入均为已有的匿名观测。要预测的是每个指定核苷酸在同一种 1M7 SHAPE 测绘实验中的归一化反应性实数，包含实验噪声和背景校正，允许负值和超过 1 的值。该读数不提供真实配对状态。数字单位在所有样本间保持相同。序列以 5′ 到 3′ 方向给出，位置从 1 开始。仅做回顾性预测。禁止设计、改造、生成或优化序列，不提供实验、合成或功能工程建议。
只使用本次消息及自身已有知识，不得查找数据、论文、文件、外部模型、历史会话或其他答案。除由调度方直接交付本任务指定材料外，不使用工具。遇到限制立即报告并停止相应操作。"""
    d=common+"""
你是独立盲测直接预测者。只处理下列记录，s 是整条实测输入，sites 给出要预测的 6 个位置。不得编写或执行程序、取用外部辅助或请求反馈。请按给定顺序逐行返回 TSV 纯文本。每行依次为原 id 和 6 个依 sites 顺序排列的十进制预测值，共 7 列，用实际制表符分隔。每个预测必须有限，位于 [-10,10]，小数点后最多 6 位。无标题、无代码围栏、无解释、不回显序列。响应仅供保管端私下接收。
"""
    packet=json.loads(rows)
    assert len(packet)==16 and all(set(x)=={'s','sites','id'} for x in packet)
    (P/'direct_only.txt').write_text(d+''.join(dump(x)+'\n' for x in packet))
    e=common+"""

你是独立的规则作者。初次提交 E0 不能接收任何样本、任务标签、基线结果或任务专用外部资料。仅从自身知识提出一条简洁、确定、可执行、可证伪的机制规则。不得拟合、回归、扫描或搜索参数，不准使用逐项记忆、查表答案、已有预测软件、教师模型或其他模型的输出。不要在本地运行，测试由保管端完成。

## 输出

返回一段完整的 Python 3.12 源码和一份分开的短说明。入口为 predict(s)，s 是单个长度 70 到 110 的大写 RNA 字符串，无元数据。返回与 s 等长的普通列表或元组，按输入顺序每位一个有限的原生 int 或 float，范围 [-10,10]。保管端只评估预先指定的实测内部位置。目标兼顾同项目、同位点、同碱基的构建体间差异方向，差值和绝对数值误差，以及单条曲线相关性。提交时解释一个预期有效条件和一个可证伪的失败条件。说明独立于源码，不超过 2,600 个 UTF-8 字节。

## 执行接口

源码不超过 12,288 UTF-8 字节和 240 行。顶层仅普通函数、单个标量常量、可选 import math。函数无类型注解、装饰器、默认参数、可变参数、下划线开头的形参。只用普通算术、分支、循环、推导式及函数调用，禁用反射、环境访问、异常处理、外部状态、类、动态执行、输出、异步和生成器函数。每个输入独立执行。每次全批用时上限 300 CPU 秒，内存上限 512 MiB。请控制复杂度。

允许的内置名称为 abs all any bool dict enumerate float int len list max min pow range reversed round set sorted str sum tuple zip。
允许的方法为 append extend pop add discard get items keys values count index find rfind startswith endswith join copy sort reverse clear update setdefault remove union intersection。
允许的 math 成员为 sqrt exp log log1p log2 log10 expm1 tanh sinh cosh sin cos pi e floor ceil fabs fsum isfinite inf copysign erf pow。
禁用双下划线名、长序列字面量、超过 160 字符的字符串、超过 32 项的容器字面量、绝对值大于 10^10 的数字字面量。请用注释代替长文档字符串。

## 后续提交

仅当调度方交付经保管端验证的上一轮反馈并明确要求继续时，才开始新一轮。从你自己的上一版完整源码出发，每轮提出一个明确机制变化，写明依据、预期改善、可能损害和若不成立应出现的反例。每轮只交一份完整新源码和一份短说明。反馈最多含 4 对真实开发集反例，每条仅一个实测位置。禁止以误差调整常数、拟合标签、穷举、多候选挑优或针对具体样本写特例。如无可辩护的机制，请停止并保留负结果。不得寻求测试信息。
"""
    (O/'E-author.md').write_text(e)
if __name__=='__main__':make()
