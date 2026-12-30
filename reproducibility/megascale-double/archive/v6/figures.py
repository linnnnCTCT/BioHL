"""Regenerate aggregate charts from public summaries. Does not load measurements."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
T=root/'tables'
F=root/'figures'
F.mkdir(exist_ok=True)
fonts={x.name for x in font_manager.fontManager.ttflist}
family=next((f for f in ['Noto Sans CJK JP','Noto Sans CJK SC','Source Han Sans CN','Microsoft YaHei','PingFang SC'] if f in fonts),'sans-serif')
mpl.rcParams.update({'font.family':family,'axes.unicode_minus':False,'font.size':11.4,'axes.spines.top':False,
 'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,
 'axes.axisbelow':True,'text.color':'#152C3B','xtick.color':'#41596D','ytick.color':'#31475C','axes.labelcolor':'#41596D','axes.titleweight':'bold'})
A='#006E79';B='#BB502E';black='#142F43';muted='#50677B';grey='#DBE5EB';light='#F3F7F8';ctl='#587692';blue='#354FA0'
def frame(title,subtitle,fig):
 fig.text(.047,.949,title,fontsize=21,weight='bold',va='top')
 fig.text(.047,.877,subtitle,fontsize=12.2,color=muted,va='top')
def save(fig,name,caption):
 fig.text(.047,.035,caption,fontsize=10.7,color=muted,va='bottom')
 fig.savefig(F/name,dpi=160,facecolor='white',metadata={'Software':'V6 S1 aggregate graphics'})
 plt.close(fig)
def dev():
 z=pd.read_csv(T/'development.csv')
 fig,axs=plt.subplots(2,1,figsize=(12.4,7.65),sharex=True)
 fig.subplots_adjust(top=.755,bottom=.142,left=.107,right=.945,hspace=.28)
 frame('开发误差下降，块内排序并未同步上升','固定开发批次包括 27 个背景和 49 个位点对。圆点为完整候选，空心菱形为最终封存版本。',fig)
 for ax,field,title,limits,ticks in [(axs[0],'interaction_mae','交互 MAE  ·  kcal/mol',(.45,.635),[.46,.50,.54,.58,.62]),(axs[1],'resolved_rho','块内 Spearman  ·  去除近常量块',(-.30,.445),[-.2,0,.2,.4])]:
  ax.set_title(title,loc='left',pad=6,fontsize=12);ax.set_ylim(*limits);ax.set_yticks(ticks);ax.grid(axis='y',color=grey,lw=.9)
  ax.set_xlim(-.3,30.4);ax.set_xticks([0,3,6,9,12,15,18,21,24,27,30])
  for name,color,winner in [('A',A,29),('B',B,30)]:
   d=z[z.arm==name].set_index('trial')
   ax.plot(d.index,d[field],color=color,lw=1.8,marker='o',ms=4.2,label=name+' 组')
   ax.plot([winner],[d.loc[winner,field]],marker='D',ms=8,mfc='white',mec=color,mew=2.2,zorder=4)
 axs[0].legend(ncol=2,loc='lower right',bbox_to_anchor=(1,1.005),frameon=False,borderaxespad=0)
 axs[0].annotate('B 第 7 轮为常量',xy=(7,.488211),xytext=(4.1,.461),fontsize=10.3,color=B,arrowprops=dict(arrowstyle='-',color=B,lw=1))
 axs[1].set_xlabel('完整开发轮次  ·  0 为反馈前起点')
 save(fig,'01-development.png','下图按 1e−12 kcal/mol 识别近常量块。A 第 1、5 轮及 B 第 7 轮无有效块，保留缺口。选优使用原始登记分数。')
def blind():
 m=pd.read_csv(T/'metrics.csv');p=pd.read_csv(T/'paired.csv')
 m=m[(m.outcome=='I')&(m.metric=='mae')].set_index('method')
 p=p[(p.outcome=='I')&(p.metric=='mae')].set_index(['first','second'])
 fig,axs=plt.subplots(1,2,figsize=(13.3,7.75))
 fig.subplots_adjust(left=.161,bottom=.15,right=.97,top=.725,wspace=.61)
 frame('两组终版误差均低于先验，仍高于纯校准','盲测覆盖 28 个已见背景、56 个未见位点对。横线为结构簇重抽的 95% 描述区间。',fig)
 entries=[('zero','零交互',ctl),('A0','A0  先验',A),('A1','A1  终版',A),('B0','B0  先验',B),('B1','B1  终版',B),('reference_median','分背景中位数',ctl),('global_median','全局中位数',ctl),('cal_A1','A1  纯校准',ctl),('cal_B1','B1  纯校准',ctl),('seq_separate_trees','分开拟合的树模型',blue)]
 pairs=[('A1','A0','A1 − A0',A),('B1','B0','B1 − B0',B),('A1','B1','A1 − B1',black),('A1','zero','A1 − 零交互',A),('B1','zero','B1 − 零交互',B),('A1','reference_median','A1 − 分背景中位数',A),('B1','reference_median','B1 − 分背景中位数',B),('A1','cal_A1','A1 − 纯校准',A),('B1','cal_B1','B1 − 纯校准',B)]
 for ax,seq,title,xlim,ticks in [(axs[0],entries,'交互 MAE  ·  越低越好',(.46,1.41),[.5,.7,.9,1.1,1.3]),(axs[1],pairs,'成对 MAE 差  ·  负值有利于前者',(-.36,.28),[-.3,-.2,-.1,0,.1,.2])]:
  ax.set_xlim(*xlim);ax.set_xticks(ticks);ax.set_ylim(len(seq)-.5,-.5);ax.set_yticks(range(len(seq)),[s[-2] for s in seq]);ax.set_title(title,fontsize=13,loc='left',pad=14);ax.grid(axis='x',color=grey)
  ax.set_xlabel('kcal/mol',labelpad=8)
  if seq==pairs:ax.axvline(0,color=black,lw=1.15)
  for i,(*keys,label,col) in enumerate(seq):
   u=m.loc[keys[0]] if seq==entries else p.loc[tuple(keys)]
   if i%2==0:ax.axhspan(i-.45,i+.45,color=light,zorder=-3)
   ax.plot([u.cluster_lo,u.cluster_hi],[i,i],color=col,lw=2.3,solid_capstyle='round')
   ax.plot(u['mean'],i,'o',color=col,ms=7,mec='white',mew=1)
   ax.text(u['mean'],i-.15,f"{u['mean']:.3f}",fontsize=9.8,color=col,ha='center',va='bottom',weight='bold')
 save(fig,'02-blind.png','单项误差的区间重叠不能判断两组差异。右图直接对同一批背景上的差值成对重抽。树模型为额外的纯序列对照。')
def direction():
 m=pd.read_csv(T/'metrics.csv');a=m[m.outcome=='I'].pivot(index='method',columns='metric',values='mean')
 g=pd.read_csv(T/'direction_controls.csv');g=g[g.channel=='concordant'].pivot(index='method',columns='metric',values='mean')
 fig,axs=plt.subplots(1,2,figsize=(12.8,7.0))
 fig.subplots_adjust(top=.715,bottom=.18,left=.125,right=.952,wspace=.38)
 frame('排序、幅值和方向提供不同的证据','左侧用全部保留循环比较排序和幅值。右侧仅看双酶交互均可辨且方向相同的循环。',fig)
 ax=axs[0];ax.set_title('块内区分与偏差',loc='left',fontsize=13,pad=14)
 for k,col,ofs in [('A0',A,(6,-16)),('A1',A,(7,3)),('B0',B,(-23,4)),('B1',B,(7,3)),('cal_A1',ctl,(6,4)),('cal_B1',ctl,(6,4)),('seq_separate_trees',blue,(6,-12))]:
  x,y=a.loc[k,['rho','bias']];label={'cal_A1':'A1 纯校准','cal_B1':'B1 纯校准','seq_separate_trees':'树模型'}.get(k,k)
  ax.scatter(x,y,s=82,c=col,edgecolors='white',zorder=4);ax.annotate(label,(x,y),xytext=ofs,textcoords='offset points',color=col,fontsize=10.5)
 for arm,col in [('A',A),('B',B)]:
  ax.annotate('',xy=tuple(a.loc[arm+'1',['rho','bias']]),xytext=tuple(a.loc[arm+'0',['rho','bias']]),arrowprops=dict(arrowstyle='->',color=col,shrinkA=6,shrinkB=6,lw=1.4))
 ax.grid(color=grey);ax.set_ylim(-1.04,0);ax.set_yticks([-1,-.8,-.6,-.4,-.2,0]);ax.set_xlim(.15,.406);ax.set_xticks([.15,.20,.25,.30,.35,.40]);ax.set_xlabel('块内 Spearman  ·  越高越好');ax.set_ylabel('平均预测减实测  ·  kcal/mol')
 ax=axs[1];ax.set_title('分方向召回率  ·  背景等权',fontsize=13,loc='left',pad=14)
 names=['A0','A1','B0','B1','constant_plus']
 for j,k in enumerate(names):
  for col,shift,cat,desc in [(ctl,-.17,'all_positive','正向'),(B,.17,'all_negative','负向')]:
   x=g.loc[k,cat];ax.barh(j+shift,x,height=.26,color=col,label=desc if j==0 else None)
   ax.text(x+.023,j+shift,f'{x:.1%}',va='center',color=col,fontsize=10.4)
 ax.set_yticks(range(5),['A0','A1','B0','B1','恒正']);ax.set_ylim(4.55,-.55);ax.set_xlim(0,1.2);ax.set_xticks([0,.25,.5,.75,1],['0','25%','50%','75%','100%']);ax.grid(axis='x',color=grey)
 ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.065),ncol=2)
 save(fig,'03-mechanism.png','双酶同向共 5,379 个循环，负向仅 195 个，涉及 16 个背景。B1 始终判正。此处为补充诊断，不能替代主终点。')
if __name__=='__main__':
 dev();blind();direction()
