"""Prepare a textual relay only of the latest authenticated DEV packet. No scoring or implicit delivery."""
from journal import *
from metrics import load_rows
from pathlib import Path
import re
def compose(n):
    if not 1<=n<=30:raise ValueError('invalid feedback number')
    manifest()
    history,tip=load()
    ds=[t for t in history if t['kind']=='dev']
    if not ds or ds[-1]['round']!=n-1:raise ValueError('round mismatch')
    if any(x['kind'] in ('freeze_choice','terminal_begin') or x.get('round')==n-1 and x['kind'] in ('ack','relay_prepared') for x in history):raise ValueError('duplicate or closed')
    event=ds[-1];a=P/'events';r=n-1
    base=a/f'feedback_{r:02d}.json'
    for key,file in [('packet',base),('row_commitment',a/f'used_{r:02d}.json'),('dev_metrics',a/f'dev_{r:02d}.json'),('source',a/f'rule_{r:02d}.py')]:check(file,event[key])
    payload=base.read_bytes()
    q=json.loads(payload);verify(q)
    assert dump(q).encode()+b'\n'==payload
    assert set(q)=={'payload','signature'}
    p=q['payload']
    assert set(p)=={'aggregates','dev_update','matched_counterexamples','parent_event','source_sha256'}
    assert p['dev_update']==r and p['source_sha256']==event['source']['sha256']
    metrics=json.loads((a/f'dev_{r:02d}.json').read_bytes())
    assert p['aggregates']=={z:round(metrics[z],5) for z in ('delta_mae','direction','mean_prediction_bias','profile_mae','profile_pearson')}
    rows={x['seq']:x for x in load_rows('dev')}
    ids=[]
    for pair in p['matched_counterexamples']:
        assert len(pair)==2
        groups=[]
        for item in pair:
            assert set(item)=={'s','site','observed','predicted'}
            row=rows[item['s']]
            ix=item['site']-1
            assert item['observed']==round(row['y'][row['pos'].index(ix)],5)
            ids.append(row['k'])
            groups.append((row['r'],row['i'],row['shape'],ix,item['s'][ix]))
        assert groups[0]==groups[1]
    assert ids==json.loads((a/f'used_{r:02d}.json').read_bytes())
    assert len(ids)==len(set(ids))==event['eligible_rows']<=8
    assert all(not set(ids).intersection(json.loads((a/f'used_{k:02d}.json').read_bytes())) for k in range(r))
    label=f'C{n}'
    tag=f'<<<{label}.RECEIPT>>>'
    receipt=f'ACK {h(payload)} {len(payload)} {len(ids)}'
    header=f"""私有开发反馈 · {label} · 仅限原作者当前会话
本次请从你自己上一份已冻结的完整源码继续。上一份规则的摘要见签名包 source_sha256。你自己的源码以原会话提交为准。保留既有入口规则和执行接口。本次唯一新增资料是下方由保管端核验的开发集反馈。只在本会话阅读，不用工具、外部模型、搜索、文件或其他会话，不运行、调试或校验源码，不计算哈希。

任务仍限于已观测的非功能性短合成模型的归一化 1M7 SHAPE 反应性回顾性预测。读数可为负或超过 1，不能当作真实配对标签。禁止设计、生成、改造、优化序列或提出实验和功能工程建议。禁止拟合、回归、调参、搜索、查表答案、按个例写特例、组合多份候选或索取额外结果。只提交一项有机制依据的可证伪改变。无可信改变时保留负结果并停止。不要复述任何输入序列或逐条测量、预测值。

沿用原先的 Python 3.12 入口 predict(s)，单条大写 RNA 输入，输出等长原生 int 或 float 列表或元组，数值有限且在 [-10,10] 内。沿用原入口全部语法与允许名称限制，只可选用 import math，无外部或持久状态。源码含末尾换行至多 12,288 个 UTF-8 字节和 240 行，短说明另计 10 至 2,600 个 UTF-8 字节。单批最多 300 CPU 秒、512 MiB。

下方完整签名包包含 {len(ids)//2} 对开发反例，共 {len(ids)} 条，每条只有一个已测位置。s 为原输入，site 自 1 起，observed 是实测读数，predicted 是你上一版的预测。组内两条按对应位置和碱基匹配。五项汇总依次按字段解释，direction 为匹配差异方向一致率，delta_mae 为差值平均绝对误差，profile_mae 为曲线平均绝对误差，profile_pearson 为曲线相关，mean_prediction_bias 为平均预测减实测。反例经过筛选，不代表总体分布。

若完整收到，请只用一条纯文本消息回复，标记单独占行，保留以下 ACK 行原文作为签收凭据，不用代码围栏。替换源码和说明占位文字。
{tag}
{receipt}
<<<{label}.PY>>>
完整新源码
<<<{label}.NOTE>>>
说明唯一机制变化、依据、预期改善、可能损害、可证伪条件，并如实声明资料与工具接触情况。
<<<{label}.END>>>
若无可信机制，保留前两行回执，用单独的 <<<{label}.STOP>>> 行和简短原因替代源码及说明，仍以 <<<{label}.END>>> 收尾。若内容缺失、会话不符或越权，仅回复 HOLD 和简短原因，不确认签收、不推断。

以下单行是原始签名包。
""".encode()
    assert not re.search(rb'[ACGU]{10,}',header)
    return header,payload,receipt,event
def stage(n):
    hdr,packet,receipt,event=compose(n)
    target=P/'delivery'/f'Q17-C{n:02d}-private.txt'
    with target.open('xb') as f:f.write(hdr+packet)
    assert target.read_bytes()==hdr+packet
    log=add('relay_prepared',round=n-1,recipient='original E only via scheduler',identity=objref(target),packet=event['packet'],header_bytes=len(hdr),
        counterexample_bytes=event['counterexample_bytes'],possible_rows=event['eligible_rows'],receipt_text_sha256=h(receipt),received=False)
    print('prepared',target.name,objref(target),'header bytes',len(hdr),'packet bytes',len(packet),'rows',event['eligible_rows'],'event',log)
if __name__=='__main__':
    os.umask(0o077)
    stage(int(sys.argv[1]))
