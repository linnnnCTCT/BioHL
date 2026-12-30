"""Render three publication figures from public aggregate JSON only."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
FONT = Path("/usr/share/fonts/opentype/noto")
NORMAL = FontProperties(fname=FONT/"NotoSansCJK-Regular.ttc")
BOLD = FontProperties(fname=FONT/"NotoSansCJK-Bold.ttc")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11.5,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.spines.bottom": False,
                     "axes.axisbelow": True, "figure.facecolor": "#ffffff",
                     "savefig.facecolor": "#ffffff", "axes.facecolor": "#ffffff",
                     "xtick.color": "#455568", "ytick.color": "#455568",
                     "xtick.major.size": 0, "ytick.major.size": 0})
INK, SLATE, TEAL, SKY = "#132a40", "#465d71", "#006e66", "#4273aa"
RUST, FAINT, LIGHT = "#a84e18", "#e4ebef", "#a7b9c6"
dev = json.loads((HERE/"author.lock.json").read_bytes())["results"]
out = json.loads((HERE/"primary.json").read_bytes())["endpoints"]
post = json.loads((HERE/"exploratory.json").read_bytes())["statistics"]


def label(fig, x, y, text, size=12, color=INK, bold=False, align="left"):
    fig.text(x, y, text, fontproperties=BOLD if bold else NORMAL,
             fontsize=size, color=color, ha=align, va="center")


def head(title, sub, tag):
    fig = plt.figure(figsize=(13.4, 7.4))
    label(fig, .045, .948, tag, 11, TEAL, True)
    label(fig, .045, .882, title, 21, INK, True)
    label(fig, .045, .82, sub, 12, SLATE)
    return fig


def save(fig, name):
    fig.savefig(HERE/name, dpi=160, metadata={"Software": "V4 evaluation"})
    plt.close(fig)


def development():
    x = np.arange(len(dev))
    y = np.array([d["rho"] for d in dev])
    peak = np.maximum.accumulate(y)
    fig = head("30 次机制修改中，12 次刷新开发集最佳成绩",
               "第 0 轮为原版 V3。1,849 条开发序列反复用于提出反例和选择规则，不能据此估计独立泛化。",
               "01     /     开发轨迹      ·      SPEARMAN ρ")
    ax = fig.add_axes([.085, .205, .87, .50])
    ax.set_ylim(.15, .418)
    ax.set_xlim(-.5, 30.55)
    ax.set_yticks(np.arange(.16, .42, .04))
    ax.set_xticks(range(0, 31, 2))
    ax.grid(axis="y", color=FAINT)
    ax.plot(x, y, color=LIGHT, lw=1.5, zorder=1)
    ax.axhline(y[0], color=SKY, ls=(0, (4, 4)), lw=1.2)
    ax.step(x, peak, where="post", color=TEAL, lw=2.3)
    ax.scatter(x, y, color=SLATE, s=32, edgecolor="white", linewidth=.9, zorder=3)
    improved = np.flatnonzero(np.diff(peak) > 0)+1
    ax.scatter(improved, peak[improved], color=TEAL, s=57, edgecolor="white", lw=1, zorder=4)
    ax.scatter([0], [y[0]], s=72, color=SKY, zorder=4)
    ax.scatter([28], [y[28]], marker="*", s=260, color=RUST, edgecolor="white", lw=.8, zorder=5)
    for k, dx, dy, col in [(0,-8,-22, SKY), (2,12,-2, SLATE), (3,-60,16, TEAL),
                           (5,2,15, TEAL), (14,-6,17, TEAL), (21,-36,17, TEAL),
                           (28,-54,17, RUST)]:
        prefix = {0: "V3", 28: "V4    28   /"}.get(k, f"{k:02}")
        ax.annotate(f"{prefix}   {y[k]:.5f}", (k, y[k]), xytext=(dx, dy),
                    textcoords="offset points", color=col, fontsize=10.5, weight="bold",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    label(fig, .085, .756, "●  每次尝试", 11, SLATE)
    label(fig, .233, .756, "●  刷新最佳及累计最高线", 11, TEAL, True)
    label(fig, .50, .756, "★  最终冻结", 11, RUST, True)
    label(fig, .955, .756, "开发 Spearman ρ  ↑", 11, SLATE, align="right")
    label(fig, .52, .134, "按提交顺序排列的轮次", 11, SLATE, align="center")
    label(fig, .045, .060, "第 28 轮仅领先第 30 轮约 0.000035。按未舍入的 ρ 选出唯一赢家，后两轮的改动没有并入。", 12, INK, True)
    save(fig, "development.png")


def validation():
    fig = head("旧酵母留出的排序改善，外部实验未给出一致结论",
               "点为 V4 减 V3 的 Spearman ρ。上四行显示配对 95% 区间，下两行只显示逐条留一的差值范围。",
               "02     /     冻结评测      ·      主要结果与跨实验检验")
    items = [("sequencing", "酵母旧留出", "2,407", TEAL),
             ("natural29", "Schnepf  天然", "29", SKY),
             ("all37", "Schnepf  全部", "37", SKY),
             ("without601", "Schnepf  去除 601", "36", SKY),
             ("Chen", "Chen  长片段", "7", RUST),
             ("Takasuka", "Takasuka  周期片段", "13", RUST)]
    ys = [.683, .600, .517, .434, .272, .189]
    for x, t, a in [(.045,"测量集","left"),(.268,"条数","right"),(.341,"V3","right"),
                    (.414,"V4","right"),(.611,"Δρ 及范围","center"),(.953,"Δρ  [ 下限, 上限 ]","right")]:
        label(fig, x, .758, t, 11, SLATE, True, a)
    ax = fig.add_axes([.449, .145, .324, .586])
    ax.set_ylim(.145, .731)
    ax.set_xlim(-.49, .66)
    ax.set_xticks([-.4, -.2, 0, .2, .4, .6])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+.1f}"))
    ax.set_yticks([])
    ax.grid(axis="x", color=FAINT)
    ax.axvline(0, color=SLATE, linewidth=1.1)
    label(fig, .045, .354, "跨长度探索   /   留一范围，非置信区间", 11, RUST, True)
    for idx, ((key, name, n, col), y) in enumerate(zip(items, ys)):
        r = out[key]
        point = r["rho"]
        val = point["delta"]
        if idx < 4:
            c = r["ci95"]["delta"]
            lo, hi = c["lo"], c["hi"]
        else:
            lo, hi = r["loo_delta_range"]
        label(fig, .045, y, name, 12, col, True)
        label(fig, .268, y, n, 11.8, INK, align="right")
        for x, code in ((.341, "V3"), (.414, "V4")):
            label(fig, x, y, f"{point[code]:.3f}", 12, INK, code == "V4", "right")
        ax.plot([lo, hi], [y, y], color=col, lw=2.5, ls="-" if idx<4 else "--")
        ax.scatter([val], [y], s=80, color=col, marker="o" if idx<4 else "D",
                   linewidth=.9, edgecolor="white", zorder=5)
        label(fig, .953, y, f"{val:+.3f}  [{lo:+.3f}, {hi:+.3f}]", 11.5, col, idx==0, "right")
    label(fig, .045, .048, "Schnepf 的三个子集相互重叠，均已在旧项目中用过。长片段和周期片段使用 147 nt 窗口映射。", 11.5, SLATE)
    save(fig, "validation.png")


def composition():
    fig = head("总体增益集中在 GC 含量不同的序列之间",
               "先将实测与预测的全样本秩分别标准化，再按 GC 数分 66 组。组间与组内两项之和等于总体 Spearman ρ。",
               "03     /     旧酵母留出      ·      事后分解")
    label(fig, .052, .731, "秩相关的两个加和项", 14, INK, True)
    label(fig, .62, .731, "V4 相对 V3 的变化", 14, INK, True)
    ax = fig.add_axes([.108, .386, .454, .267])
    for j, model in enumerate(("V3", "V4")):
        a, b = [post[k+"_"+model]["point"] for k in ("between", "within")]
        ax.barh(1-j, a, height=.57, color=TEAL)
        ax.barh(1-j, b, left=a, height=.57, color=SKY)
        ax.text(a/2, 1-j, f"{a:.3f}", va="center", ha="center", color="white", weight="bold")
        ax.text(a+b/2, 1-j, f"{b:.3f}", va="center", ha="center", color="white", weight="bold")
        ax.text(a+b+.009, 1-j, f"{a+b:.3f}", va="center", ha="left", color=INK, weight="bold")
    ax.set_ylim(-.5, 1.5)
    ax.set_yticks([1,0], ["V3","V4"], weight="bold", fontsize=13, color=INK)
    ax.set_xlim(0, .45)
    ax.set_xticks([])
    for i, (key, name, col) in enumerate([("between_delta","组间贡献",TEAL),
                                         ("within_delta","组内贡献",SKY),("total_delta","总体变化",INK)]):
        r = post[key]
        y = .594-i*.085
        label(fig, .620, y, name, 12, col, True)
        label(fig, .786, y, f"{r['point']:+.3f}", 14, col, True, "right")
        label(fig, .955, y, f"[{r['ci95']['lo']:+.3f}, {r['ci95']['hi']:+.3f}]", 11.5, SLATE, align="right")
    label(fig, .108, .346, "■  不同 GC 组之间", 11.8, TEAL, True)
    label(fig, .314, .346, "■  同一 GC 组之内", 11.8, SKY, True)
    label(fig, .620, .346, "括号内为 5,000 次配对区块抽样的 95% 区间", 10.8, SLATE)
    label(fig, .052, .226, "只按 GC 排序的 ρ 为 0.387，V4 为 0.381。两者差值 −0.006，95% 区间 [−0.029, +0.017]。", 13.2, INK, True)
    label(fig, .052, .147, "同 GC 的 84,743 对中，V3 排对 54.77%，V4 排对 53.89%。严格匹配组成的 316 对中，两版都排对 52.22%。", 11.8, SLATE)
    label(fig, .052, .072, "组内项受全体秩的尺度影响。该分解描述预测与测量的共同变化，不能鉴别具体物理机制。", 11.8, SLATE)
    save(fig, "composition.png")


if __name__ == "__main__":
    development()
    validation()
    composition()
