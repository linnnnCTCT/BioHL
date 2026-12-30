"""Draw development trajectories directly from the archived aggregate ledgers."""
import csv
import hashlib
from html import escape
from itertools import accumulate
from pathlib import Path

ARCHIVE = Path(__file__).resolve().parents[1] / "reproducibility"
INK, TEXT, GRID = "#102b40", "#435d70", "#d9e3eb"
BLUE, TEAL, OCHRE, SLATE = "#175bbe", "#007969", "#ab570f", "#637487"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(study, filename):
    base = ARCHIVE / study
    source = base / filename
    checks = (base / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    expected = hashlib.sha256(source.read_bytes()).hexdigest()
    check(f"{expected}  {filename}" in checks, f"Changed ledger: {source}")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def array_series():
    ridge = read("array-melt", "v7/A/results.csv")
    energy = read("array-melt", "am-mech/evaluation/dev46.csv")
    check([int(r["index"]) for r in ridge] == list(range(31)), "Array Melt ridge order")
    check([int(r["model"]) for r in energy] == list(range(1, 47)), "Array Melt energy order")
    check(all(r["n"] == "1315" for r in ridge) and all(r["dev_n"] == "1315" for r in energy),
          "Unexpected Array Melt development split")
    check([int(r["control"]) for r in ridge] == [1] + [0] * 30, "Unexpected control")
    # The label-free control is separate from the 30 fitted candidates.
    return [float(r["mae"]) for r in ridge[1:]], [float(r["dev_mae"]) for r in energy]


def mfass_series():
    matched = read("mfass/v33", "history/candidates.csv")
    loco = read("mfass/loco", "archive/MFASS-R1-REF-DEV.csv")
    check(len(matched) == 91 and len(loco) == 60, "Incomplete MFASS search")
    prior, *entries = matched
    check(prior["batch"] == "0" and prior["arm"] == "P", "Missing shared prior")
    check(all(r["DEV_记录数"] == "6540" and r["DEV_阳性数"] == "286" for r in loco),
          "Unexpected MFASS development split")

    def winners(group, study):
        is_loco = study == "loco"
        records, arm, batch, field, count, size = (
            (loco, "组别", "批次", "合并AP", 6, 5) if is_loco else
            (entries, "arm", "batch", "dev_ap", 10, 3))
        ids, values = [], []
        for index in range(1, count + 1):
            rows = [r for r in records if r[arm] == group and int(r[batch]) == index]
            check(len(rows) == size, f"{study} {group} round {index}")
            top = max(rows, key=lambda r: float(r[field]))
            if is_loco:
                check(top["批次领先"] == "1", "Round winner disagrees with MFASS ledger")
            ids.append(int(top["候选" if is_loco else "candidate"][1:]))
            values.append(float(top[field]))
        return ids, values if is_loco else [float(prior["dev_ap"])] + values

    left = [winners(group, "matched") for group in "ABC"]
    right = [winners(group, "loco") for group in "AB"]
    # Annotations describe these specific winners. Fail if a different candidate wins.
    check([left[0][0][i] for i in (0, 3, 9)] == [3, 11, 29], "Check matched annotations")
    check([right[0][0][2], right[0][0][4], right[1][0][5]] == [14, 24, 30], "Check LOCO annotations")
    return [scores for _, scores in left], [scores for _, scores in right]


class Chart:
    def __init__(self, title, desc):
        self.svg = [
            '<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="590" '
            'viewBox="0 0 1240 590" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(desc)}</desc>',
            '<rect x="1" y="1" width="1238" height="588" rx="14" fill="#fff" stroke="#d5dfe7" stroke-width="2"/>',
            '<g font-family="Arial, Helvetica, PingFang SC, Microsoft YaHei, sans-serif" '
            'font-variant-numeric="tabular-nums">',
        ]
        self.text(30, 43, title, INK, 26, 700)
        self.line(30, 66, 1210, 66, GRID)
        self.line(620, 87, 620, 565, GRID)

    def text(self, x, y, value, color=TEXT, size=19, weight=400, anchor="start"):
        self.svg.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" '
                        f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(value))}</text>')

    def line(self, x1, y1, x2, y2, color, width=1.35, dash="none"):
        self.svg.append(f'<line x1="{x1:.2f}" x2="{x2:.2f}" y1="{y1:.2f}" y2="{y2:.2f}" '
                        f'stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')

    def dot(self, x, y, r, color, outline="none", stroke=0):
        self.svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" '
                        f'stroke="{outline}" stroke-width="{stroke}"/>')

    def legend(self, x, y, color, name, dash="none"):
        self.line(x, y-6, x+28, y-6, color, 3.5, dash)
        self.text(x+36, y, name, TEXT, 18)

    def finish(self):
        return "\n".join(self.svg + ["</g></svg>"]) + "\n"


class Panel:
    def __init__(self, chart, side, heading, ticks, levels, xlabel, end_labels=False):
        self.c = chart
        self.left = 30 + side * 620
        self.right = self.left + 560
        self.x0 = self.left + 61
        self.x1 = self.right - (90 if end_labels else 22)
        self.y0, self.y1 = 376, 164
        self.first = ticks[0]
        self.x = lambda i: self.x0 + (i-ticks[0]) * (self.x1-self.x0) / (ticks[-1]-ticks[0])
        self.y = lambda v: self.y0 - (v-levels[0]) * (self.y0-self.y1) / (levels[-1]-levels[0])
        chart.text(self.left, 105, heading, INK, 23, 700)
        for value in levels:
            chart.line(self.x0, self.y(value), self.x1, self.y(value), GRID)
            chart.text(self.x0-12, self.y(value)+6, f"{value:.2f}", TEXT, 18, anchor="end")
        for ix in ticks:
            chart.text(self.x(ix), self.y0+26, ix, TEXT, 18, anchor="middle")
        chart.text((self.x0+self.x1)/2, 431, xlabel, TEXT, 18, 600, "middle")
        chart.line(self.left, 449, self.right, 449, GRID)

    def trace(self, values, color, dash="none", running=False, dy=0):
        check(all(self.y1-0.01 <= self.y(v) <= self.y0+0.01 for v in values), "Point outside axis")
        best = list(accumulate(values, min)) if running else values
        points = [(self.x(i), self.y(v)) for i, v in enumerate(best, self.first)]
        path = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        self.c.svg.append(f'<polyline points="{path}" fill="none" stroke="{color}" '
                          f'stroke-width="3.6" stroke-linejoin="round" stroke-dasharray="{dash}"/>')
        for (x, y), raw, drawn in zip(points, values, best):
            if raw != drawn:
                self.c.dot(x, self.y(raw), 4.2, "#fff", color, 1.8)
            else:
                self.c.dot(x, y, 4.5 if running else 5.2, color, "#fff", 1.2)
        if not running:
            self.c.text(self.x1+12, points[-1][1]+6+dy, f"{best[-1]:.4f}", color, 18, 700)

    def note(self, row, index, value, label, color, offset):
        x, y = self.x(index), self.y(value)
        self.c.line(x, y, x, y+offset, color, 1.7)
        self.c.dot(x, y, 6.5, color, "white", 1.8)
        yrow = 477 + row * 39
        for cx, cy in [(x, y+offset), (self.left+16, yrow)]:
            self.c.dot(cx, cy, 15.5, color, "white", 1.5)
            self.c.text(cx, cy+5.7, index, "white", 16, 700, "middle")
        self.c.text(self.left+44, yrow+6, label, INK, 19)
        self.c.text(self.right, yrow+6, f"{value:.4f}", color, 20, 700, "end")


def array_melt(zh):
    ridge, energy = array_series()
    title = "Array Melt  ·  开发集 MAE ↓  (kcal/mol)" if zh else "Array Melt  ·  Development MAE ↓  (kcal/mol)"
    desc = ("两组分别评估 30 和 46 个候选。线为截至当前的最低 MAE，圆点为各次实测值。" if zh else
            "All 30 ridge and 46 energy candidates on 1,315 development hairpins. Lines track the running minimum.")
    c = Chart(title, desc)
    c.legend(801, 42, INK, "迄今最低 MAE" if zh else "Best so far")
    c.dot(1007, 36, 5, "white", SLATE, 2)
    c.text(1022, 42, "未刷新最低值" if zh else "Other candidates", TEXT, 18)
    axis = "迭代序号（按候选顺序）" if zh else "Iteration (candidate order)"
    for side, series, heading, xs, ys, color, events in [
        (0, ridge, "开放式算法探索" if zh else "Open-ended HL",
         [1, 5, 10, 15, 20, 25, 30], [.15, .25, .35, .45, .55], BLUE, [
             (6, "缺陷两侧的局部环境", "Local context on both sides of a defect"),
             (12, "分别预测焓和熔点", "Predict enthalpy and melting point separately"),
             (20, "扩大缺陷两侧的观察范围", "Extend the window on both sides")]),
        (1, energy, "机制驱动建模" if zh else "Mechanism-driven HL",
         [1, 10, 20, 30, 40, 46], [.21, .24, .27, .30, .33], TEAL, [
             (9, "加入弱折叠响应", "Model the weak-folding response"),
             (23, "分别估计两侧茎段的能量", "Estimate energy on each side of a defect"),
             (36, "只计相邻茎段的堆叠作用", "Restrict stacking terms to nearby pairs")]),
    ]:
        panel = Panel(c, side, heading, xs, ys, axis)
        c.text(panel.right, 105, f"{series[0]:.4f} → {min(series):.4f}", color, 21, 700, "end")
        caption = (("结构特征岭回归，30 个候选" if zh else "Ridge regression · 30 candidates") if not side else
                   ("茎区能量模型，46 个候选" if zh else "Stem energy models · 46 candidates"))
        c.text(panel.left, 134, caption, TEXT, 18)
        panel.trace(series, color, running=True)
        for j, (i, cn, en) in enumerate(events):
            check(series[i-1] == min(series[:i]), f"Check improvement at iteration {i}")
            panel.note(j, i, series[i-1], cn if zh else en, color,
                       40 if side and i == 9 else -43)
    return c.finish()


def mfass(zh):
    matched, loco = mfass_series()
    title = "MFASS  ·  开发集 AP ↑" if zh else "MFASS  ·  Development AP ↑"
    desc = ("左图每轮每组取三个候选中的最高 AP，右图取五个候选中的最高 AP。两组开发集不同。" if zh else
            "Best average precision within each round. Three candidates per arm in the matched study, "
            "five in the LOCO study. Different development sets and scales.")
    c = Chart(title, desc)
    c.text(1208, 43, "各组当轮最高 AP" if zh else "Highest AP in each round, by method", TEXT, 20, 500, "end")
    left = Panel(c, 0, "同批变异对照 · 9,664 条开发记录" if zh else "Matched study · 9,664 dev variants",
                 range(11), [.35, .36, .37, .38, .39, .40, .41, .42],
                 "反馈轮次（每组每轮 3 个候选）" if zh else "Feedback round · 3 candidates per method", True)
    right = Panel(c, 1, "LOCO 研究 · 6,540 条开发记录" if zh else "LOCO study · 6,540 dev variants",
                  range(1, 7), [.15, .20, .25, .30, .35],
                  "反馈轮次（每组每轮 5 个候选）" if zh else "Feedback round · 5 candidates per method", True)
    c.legend(30, 136, BLUE, "剪接分类器" if zh else "Classifier")
    c.legend(185, 136, SLATE, "剪接规则" if zh else "Rules", "7 4")
    c.legend(306, 136, OCHRE, "规则加分组反馈" if zh else "Rules + subgroup feedback", "3 4")
    c.legend(650, 136, BLUE, "序列集成模型" if zh else "Sequence ensemble")
    c.legend(914, 136, TEAL, "剪接竞争模型" if zh else "Splice competition model", "8 4")
    left.trace(matched[2], OCHRE, "3 4", dy=6)
    left.trace(matched[1], SLATE, "7 4", dy=-6)
    left.trace(matched[0], BLUE)
    right.trace(loco[1], TEAL, "8 4")
    right.trace(loco[0], BLUE)
    for row, (i, cn, en) in enumerate([
        (1, "加入局部短词特征", "Add local sequence features"),
        (4, "加入局部组成与重复特征", "Add local composition and repeat features"),
        (10, "调整边界附近的分数变换", "Rescale scores near splice boundaries"),
    ]):
        left.note(row, i, matched[0][i], cn if zh else en, BLUE, -46 if i == 1 else 39)
    for row, (group, i, cn, en, offset) in enumerate([
        (0, 3, "加入局部特征的交互项", "Include interactions between features", -39),
        (0, 5, "融合浅树和逻辑回归预测", "Average tree and logistic predictions", 39),
        (1, 6, "合并后期检查与受限竞争项", "Combine late checks and limited competition", 39),
    ]):
        right.note(row, i, loco[group][i-1], cn if zh else en, TEAL if group else BLUE, offset)
    return c.finish()


def render_all():
    for lang in ("en", "zh"):
        for name, chart in [("array-melt", array_melt), ("mfass", mfass)]:
            yield f"{name}-iterations-{lang}.svg", chart(lang == "zh")


if __name__ == "__main__":
    for name, svg in render_all():
        Path(__file__).with_name(name).write_text(svg, encoding="utf-8")
