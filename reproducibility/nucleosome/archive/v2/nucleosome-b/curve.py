"""Draw the adaptive search trajectory from aggregate CSV files using the stdlib."""

import csv
from pathlib import Path


def csvdata(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f))


def draw():
    t = csvdata("trajectory.csv")
    baseline, *rest = csvdata("ledger.csv")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="556" viewBox="0 0 1020 556">',
        "<title>Nucleosome B, adaptive selection history</title>",
        "<desc>Running leader on grouped cross-validation and development data, plus combined score. All proposals scored on the same reusable splits.</desc>",
        '<rect width="1020" height="556" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, sans-serif" fill="#142640">',
    ]

    def text(x, y, label, size=14, align="start", color="#142640", weight=400):
        svg.append(
            f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{align}" font-size="{size}" font-weight="{weight}">{label}</text>'
        )

    def line(x1, y1, x2, y2, color, width=1.0, dash=""):
        style = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"{style}/>'
        )

    def coord(i):
        return round(76 + (i - 1) * 833 / 29, 1)

    def height(score):
        return round(455 - (float(score) - 0.35) * 2350, 1)

    text(36, 42, "Nucleosome B   /   Search history", 25, weight=700)
    text(
        36,
        66,
        "The lines follow the candidate with the highest combined score so far. Each dot is one proposal’s combined score.",
        14,
    )
    for i in range(35, 51, 3):
        h = height(i / 100)
        line(73, h, 924, h, "#dee6ed")
        text(61, h + 5, f"{i / 100:.2f}", 13, "end")
    for i in [1, 5, 10, 15, 20, 25, 30]:
        text(coord(i), 480, str(i), 13, "middle")
    text(492, 501, "Round", 13, "middle")
    for r in rest:
        i = int(r["id"][:2])
        x = coord(i) + 4 * ("abc".index(r["id"][-1]) - 1)
        svg.append(
            f'<circle cx="{x}" cy="{height(r["score"])}" r="3.2" fill="#abbccc"/>'
        )
    for field, color, label, x in [
        ("best_dev", "#06756c", "Dev Spearman", 78),
        ("best_score", "#6948ac", "Combined score", 336),
        ("best_cv", "#a54716", "Mean grouped CV Spearman", 600),
    ]:
        line(x, 89, x + 24, 89, color, 3)
        text(x + 34, 94, label, 14, color=color, weight=600)
        pts = " ".join(f"{coord(int(p['round']))},{height(p[field])}" for p in t)
        svg.append(
            f'<polyline points="{pts}" stroke="{color}" fill="none" stroke-width="3" stroke-linejoin="round"/>'
        )
        value = float(t[-1][field])
        svg.append(f'<circle cx="909" cy="{height(value)}" r="4.5" fill="{color}"/>')
        text(924, height(value) + 5, f"{value:.4f}", 15, color=color, weight=700)
    h = height(baseline["score"])
    line(76, h, 909, h, "#566777", 1.5, "7 4")
    text(916, h + 4, f"{float(baseline['score']):.4f}", 13, color="#566777")
    text(
        36,
        534,
        "Dashed line shows the fixed reference score. Both grouped CV and dev were reused during search.",
        14,
        color="#415269",
    )
    svg.append("</g></svg>")
    Path("curve.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    draw()
