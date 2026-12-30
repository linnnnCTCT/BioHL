"""Rebuild the README trajectories and the Array Melt test comparison offline."""
import csv
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
INK, MUTED, PAPER = "#142E41", "#435E72", "#788EA1"
OPEN, MECH, LOCAL = "#075CC4", "#007D6C", "#435E72"


def render(language):
    zh = language == "zh"
    with (HERE.parent / "data/scores.csv").open(encoding="utf-8") as f:
        errors = {r["method"]: r["value"] for r in csv.DictReader(f)
                  if r["panel"] in ("array_melt_test", "array_melt_energy") and r["metric"] == "dG37_MAE"}
    with (HERE.parent / "data/references.csv").open(encoding="utf-8") as f:
        errors["Rich"] = next(r["value"] for r in csv.DictReader(f)
                              if r["benchmark"] == "Array Melt" and r["model"] == "Rich")
    rows = [
        ("Ridge regression", "结构特征岭回归" if zh else "Ridge regression", OPEN, "开放式算法探索" if zh else "Open-ended HL"),
        ("Archived GNN", "GNN", PAPER, "论文图 5 存档" if zh else "Paper · Fig. 5 archive"),
        ("Stem context model", "茎区上下文模型" if zh else "Stem context model", MECH, "机制驱动建模" if zh else "Mechanism-driven HL"),
        ("Stem asymmetry model", "茎区不对称模型" if zh else "Stem asymmetry model", MECH, "机制驱动建模" if zh else "Mechanism-driven HL"),
        ("Rich refit", "Rich 重拟合" if zh else "Rich refit", LOCAL, "本研究的物理参照" if zh else "Local energy baseline"),
        ("Rich", "Rich", PAPER, "论文表 1，原始精度" if zh else "Paper · Table 1"),
    ]
    title = "Array Melt · 1,438 条原论文测试发夹" if zh else "Array Melt · 1,438 test hairpins"
    caption = "ΔG₃₇ 平均绝对误差 (kcal/mol)，越低越好" if zh else "ΔG₃₇ MAE (kcal/mol) · lower is better"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="386" viewBox="0 0 1080 386" role="img" aria-labelledby="title desc">',
           f'<title id="title">{title}</title>', f'<desc id="desc">{caption}. ' +
           ', '.join(f'{label} {float(errors[key]):.2f}' if key == "Rich" else
                     f'{label} {float(errors[key]):.4f}' for key, label, _, _ in rows) + '.</desc>',
           '<rect width="1080" height="386" rx="14" fill="#F6F9FC"/>',
           '<g font-family="Arial, Helvetica, PingFang SC, Microsoft YaHei, sans-serif" font-variant-numeric="tabular-nums">']

    def label(x, y, s, color=INK, size=21, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{escape(s)}</text>')

    label(30, 43, title, INK, 26, 700)
    label(1048, 42, caption, MUTED, 20, 400, "end")
    start, scale = 286, 950
    for i in range(5):
        x = start + i * scale // 10
        svg.append(f'<path d="M{x} 68 V339" stroke="#CFDBE5" stroke-width="1"/>')
        label(x, 367, f"{i / 10:.1f}", MUTED, 17, 400, "middle")
    for i, (key, name, color, note) in enumerate(rows):
        y = 91 + i * 45
        v = float(errors[key])
        label(30, y + 7, name, INK, 20, 600)
        svg.append(f'<rect x="{start}" y="{y-10}" width="{v*scale:.3f}" height="20" rx="3" fill="{color}"/>')
        label(755, y + 7, errors[key] if key == "Rich" else f"{v:.4f}", INK, 22, 700, "end")
        label(794, y + 7, note, MUTED, 20)
    svg.append('</g></svg>')
    return "\n".join(svg) + "\n"


def all_figures():
    from runpy import run_path

    for lang in ("en", "zh"):
        yield f"hairpins-{lang}.svg", render(lang)
    yield from run_path(str(HERE / "iterations.py"))["render_all"]()


if __name__ == "__main__":
    for name, svg in all_figures():
        (HERE / name).write_text(svg, encoding="utf-8")
