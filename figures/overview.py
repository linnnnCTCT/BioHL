"""Render the overview from the public aggregate data, with no external dependencies."""
from pathlib import Path
import csv
from html import escape

ROOT=Path(__file__).resolve().parents[1]

def all_figures():
    values={(r["panel"],r["metric"],r["method"]):float(r["value"]) for r in csv.DictReader((ROOT/"data/scores.csv").open(encoding="utf-8"))}
    for zh in (False,True):
        chunks=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="555" viewBox="0 0 1200 555" role="img" aria-label="BioHL workflow and results">',
        '<rect width="1200" height="555" rx="20" fill="#F8FAFC"/><style>text{font-family:Arial,"Noto Sans CJK SC","PingFang SC",sans-serif;fill:#132638}.title{font-size:27px;font-weight:700}.meta{font-size:16px;fill:#536678}.step{font-size:19px;font-weight:700}.label{font-size:15px}.value{font-size:17px;font-weight:700}</style>']
        def txt(x,y,s,cls="label",extra=""):
            chunks.append(f'<text x="{x}" y="{y}" class="{cls}" {extra}>{escape(s)}</text>')
        def rect(x,y,w,h,color,stroke="none",rx=8):
            chunks.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{color}" stroke="{stroke}"/>')
        txt(38,45,"从隐性理解到可执行规则" if zh else "From implicit understanding to executable rules","title")
        txt(38,73,"GPT-6.3 Astra  ·  DNA / RNA / Protein  ·  7 benchmarks","meta")
        cards=[("提出算法或机制假说","Write a program or hypothesis"),("实验测量反馈","Experimental feedback"),("迭代修订并冻结程序","Revise and freeze"),("独立留出评测","Evaluate on held-out data")]
        for i,(cn,en) in enumerate(cards):
            x=38+288*i;rect(x,91,260,62,"#E8F2EF","#B7D8D1")
            txt(x+13,128,cn if zh else en,"step" if zh else "label")
            if i!=3:txt(x+266,127,"→","step")
        txt(38,182,"A  开放式算法探索    •    B  机制驱动建模" if zh else "A  Open-ended algorithm exploration     •     B  Mechanism-driven modeling","meta")
        rect(38,201,555,322,"#FFFFFF","#DDE5EC",12)
        rect(607,201,555,322,"#FFFFFF","#DDE5EC",12)
        txt(58,235,"Array Melt · 折叠自由能" if zh else "Array Melt · Folding free energy","step")
        txt(58,259,"原文测试集 1,438 条发夹  ·  MAE ↓" if zh else "Original test split · 1,438 hairpins · MAE ↓","meta")
        txt(627,235,"MFASS · 剪接变异效应" if zh else "MFASS · Splice disruption","step")
        txt(627,259,"同一测试集 9,275 条变异  ·  AP ↑" if zh else "Matched test · 9,275 variants · AP ↑","meta")
        array=[("A · 开放式 HL","A · Open-ended HL","array_melt_test","dG37_MAE","Ridge regression","#187B6D"),("B · 机制驱动 HL","B · Mechanism-driven HL","array_melt_energy","dG37_MAE","Stem context model","#428BBA"),("有监督 GNN","Supervised GNN","array_melt_test","dG37_MAE","Archived GNN","#9CA9B7"),("重拟合 Rich","Rich refit","array_melt_energy","dG37_MAE","Rich refit","#9CA9B7")]
        splice=[("A · 开放式 HL","A · Open-ended HL","mfass_test","AP","Fitted splice classifier","#187B6D"),("AlphaGenome 1","AlphaGenome 1","mfass_test","AP","AlphaGenome 1","#9CA9B7")]
        for group,x,scale in ((array,58,.36),(splice,627,.50)):
            for i,(cn,en,p,m,k,color) in enumerate(group):
                y=293+i*45;v=values[p,m,k]
                txt(x,y+16,cn if zh else en)
                w=v/scale*225
                rect(x+195,y,225,22,"#EDF2F6",rx=4);rect(x+195,y,w,22,color,rx=4)
                txt(x+435,y+16,f"{v:.4f}","value")
        txt(58,492,"原始划分：A 比 GNN 低 7.66%；B 比 Rich 重拟合低 33.6%" if zh else "A: 7.66% below GNN · B: 33.6% below Rich refit","meta")
        txt(627,421,"原文匹配评测：A 仍低于 AlphaGenome 1" if zh else "Matched evaluation: A remains below AlphaGenome 1","meta")
        txt(627,452,"不同 LOCO 协议的文献对照见结果页" if zh else "Separate LOCO protocol references: see results","meta")
        txt(38,543,"Data: data/scores.csv  ·  Frozen-test aggregate point estimates","meta")
        chunks.append('</svg>\n')
        yield f'biohl-overview-{"zh" if zh else "en"}.svg','\n'.join(chunks)

if __name__=="__main__":
    for n,svg in all_figures():
        (ROOT/"figures"/n).write_text(svg,encoding="utf-8")
