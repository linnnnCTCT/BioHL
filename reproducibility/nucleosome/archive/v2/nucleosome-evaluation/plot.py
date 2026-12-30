"""Regenerate the report figure from aggregates only. Requires Noto Sans CJK."""
import os
from pathlib import Path
import csv
import json

root = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(root/"work/matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME",str(root/"work/cache"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

base = root / "results"
with (base/"trajectory.csv").open() as f:
    rows = list(csv.DictReader(f))
out = json.loads((base/"outcomes.json").read_text())
ink="#172C3B"
grey="#4A6373"
green="#007B72"
orange="#B84C18"
matplotlib.rcParams.update({"font.family":["DejaVu Sans","Noto Sans CJK JP"],
    "font.size":11,"text.color":ink,"axes.labelcolor":grey,
    "xtick.color":grey,"ytick.color":grey,"axes.spines.top":False,
    "axes.spines.right":False,"axes.spines.left":False,"axes.spines.bottom":False,
    "axes.axisbelow":True,"xtick.major.size":0,"ytick.major.size":0})
fig=plt.figure(figsize=(13.2,9.2),facecolor="#FBFCFD",dpi=150)
fig.text(.055,.94,"酵母 150 nt   /   开发搜索与冻结验证",fontsize=22,weight="bold")
fig.text(.055,.896,"每位作者按 90 个有效候选计数。只有 A 30b 晋级。开发集与训练内交叉验证均被反复使用。",color=grey,fontsize=12)
ticks=[10,20,40,60,90]
for i,(field,title,lim,yt) in enumerate([
    ("raw_best_dev","累计最高开发集 Spearman ρ",(.365,.506),[.38,.41,.44,.47,.50]),
    ("native_score","按各自规则累计最高综合分",(.35,.472),[.36,.385,.41,.435,.46])]):
    ax=fig.add_axes([.078+i*.49,.612,.365,.212],facecolor="none")
    ax.set_title(title,loc="left",fontsize=14,fontweight="bold",pad=13)
    for author,color,marker in [("A",green,"o"),("B",orange,"s")]:
        scores = np.array([float(r[field]) for r in rows if r["author"]==author])
        ax.step(np.arange(1,91),scores,where="post",color=color,lw=2.5)
        ax.scatter(ticks,scores[np.array(ticks)-1],s=38,color=color,marker=marker,zorder=4,edgecolor="white",linewidth=.6)
        offset = (4 if author=="A" else -4) if i==0 else 0
        ax.annotate(f"{author}  {scores[-1]:.4f}",(90,scores[-1]),xytext=(7,offset),
                    textcoords="offset points",ha="left",va="center",color=color,fontsize=10,weight="bold")
    ax.set(xlim=(0,91),ylim=lim,yticks=yt,xticks=ticks,xlabel="有效候选数")
    ax.grid(axis="y",color="#dfe6eb")
fig.text(.055,.513,"综合分中，A 的开发与折均权重为 1∶1，B 为 1∶2。两条综合分曲线的标尺含义不同。",color=grey)
fig.add_artist(Line2D([.055,.953],[.486,.486],transform=fig.transFigure,color="#CBD7E1",lw=1))
fig.text(.055,.435,"A 30b 与对照的配对差值",fontsize=16,weight="bold")
fig.text(.055,.397,"Δρ = A 30b − 对照。点在零线右侧表示 A 的秩相关更高。两种读出来自同一批探针。",color=grey)
keys=["mlsmooth","nnlong","F_ridge100","F_mlp32","no_direction","no_residual_forests"]
labels=["阶段一 SVR","阶段一 MLP","同特征 Ridge","同特征 MLP","去方向位置项","去残差树"]
for i,(dataset,title,color) in enumerate([("sequencing","测序富集",green),("array","芯片信号",orange)]):
    ax=fig.add_axes([.187+i*.415,.114,.301,.217],facecolor="none")
    ax.set_title(title,loc="left",color=color,fontsize=13,fontweight="bold",pad=9)
    for j,k in enumerate(keys):
        y=5-j
        if j%2==0:
            ax.axhspan(y-.45,y+.45,color="#EDF2F6",zorder=0)
        r=out[dataset]["models"][k]
        a,b=r["delta_ci"]["lo"],r["delta_ci"]["hi"]
        ax.plot([a,b],[y,y],color=color,lw=2.6,solid_capstyle="round")
        ax.scatter(r["delta"],y,color=color,s=50,edgecolor="white",linewidth=.7,zorder=4)
        ax.text(.072,y,f'{r["delta"]:+.4f}',va="center",color=color,fontsize=10,weight="bold")
    ax.axvline(0,lw=1.15,color="#475965",zorder=1)
    ax.set(xlim=(-.02,.07),ylim=(-.55,5.55),yticks=range(5,-1,-1),
           yticklabels=labels if i==0 else [""]*6,xticks=[-.02,.00,.02,.04,.06])
    ax.grid(axis="x",color="#dce4ea")
    ax.tick_params(axis="y",pad=9)
fig.text(.055,.031,"横线为 95% 百分位区间。固定 4 条染色体，在各染色体内对 231 个区块成对重采样 5,000 次，每次重新计算并列秩。",color=grey,fontsize=10.8)
fig.savefig(base/"verification.png",dpi=150,metadata={"Software":"Matplotlib"})
