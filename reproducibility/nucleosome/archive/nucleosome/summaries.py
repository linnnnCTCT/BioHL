"""Regenerate publication tables and figure using only public aggregates."""

import csv
import json
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, FormatStrFormatter

OUT = Path("results")
UNITS = ["spearman", "pearson", "rmse", "mae"]
FAMILIES = dict(
    Reference="zero cal gc",
    HL="table mechanics compact pairs triples bag edge patch ranks lean",
    ML="ml3 ml4 ml5 mlbag mlsame mlreg mlrbf mlsmooth mlpoly mltree",
    NN="nnsmall nnwide nndeep nnlong nnbag nnfour nncnn3 nncnn7 nncnn2 nncnn2long",
)
SHOW = [
    ("zero", "Blind prior"),
    ("gc", "GC fraction"),
    ("ml3", "3-mer ridge"),
    ("nncnn7", "One-hot CNN"),
    ("patch", "HL · ridge"),
    ("mlsmooth", "RBF SVR"),
    ("nnlong", "Feature MLP"),
]
COLORS = dict(patch="#087E75", mlsmooth="#2560A4", nnlong="#AA4E27")


def read(name):
    return json.loads((OUT / name).read_text())


def tables():
    dev, result = read("development.json"), read("test.json")
    with (OUT / "development.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        keys = [
            "n_fit",
            "n_dev",
            "state_bytes",
            "fit_sec",
            "dev_sec",
            "cpu_sec",
            "peak_rss_kib",
        ]
        writer.writerow(
            [
                "family",
                "candidate",
                "parent",
                "fitted",
                *UNITS,
                *keys,
                "fixed",
                "broken",
                "still_large",
            ]
        )
        for cat, names in FAMILIES.items():
            for name in names.split():
                r = dev[name]
                writer.writerow(
                    [
                        cat,
                        name,
                        r.get("parent", ""),
                        r["model"]["fitted"],
                        *[r["dev"][k] for k in UNITS],
                        *[r[k] for k in keys],
                        *[
                            r.get("changes", {}).get(k, "")
                            for k in ("fixed", "broken", "still_large")
                        ],
                    ]
                )
    with (OUT / "test.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["candidate", "metric", "estimate", "lower95", "upper95"])
        for n in read("freeze.json")["contestants"]:
            for k in UNITS:
                writer.writerow([n, k, result["points"][n][k], *result["ci95"][n][k]])
            if n in result["hl_minus"]:
                d = result["hl_minus"][n]
                writer.writerow([n, "HL_minus_Spearman", d["delta"], *d["ci95"]])


def forest():
    r = read("test.json")
    mpl.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 10, "axes.unicode_minus": True}
    )
    fig = plt.figure(figsize=(10.2, 5.65), facecolor="#ffffff")
    fig.text(
        0.045,
        0.932,
        "Ranking relative nucleosome affinity",
        fontsize=19,
        color="#172D3D",
        weight="bold",
    )
    fig.text(
        0.046,
        0.878,
        f"GSM355007  /  ES yeast oligos  /  {r['n']:,} held-out sequences on four chromosomes",
        fontsize=11,
        color="#4B6272",
    )
    fig.text(0.046, 0.775, "Test Spearman", weight="bold", color="#172D3D", fontsize=12)
    fig.text(
        0.616, 0.775, "Paired difference", weight="bold", color="#172D3D", fontsize=12
    )
    ax = fig.add_axes([0.182, 0.216, 0.31, 0.51])
    pair = fig.add_axes([0.649, 0.216, 0.294, 0.40])
    for plot in [ax, pair]:
        for spine in plot.spines.values():
            spine.set_visible(False)
        plot.tick_params(length=0, colors="#455D6B", pad=7)
        plot.grid(axis="x", color="#E0E8EB", lw=0.8)
        plot.set_axisbelow(True)
        plot.xaxis.set_major_locator(MaxNLocator(5))
        plot.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    for i, (n, label) in enumerate(SHOW):
        y = len(SHOW) - i - 1
        x = r["points"][n]["spearman"]
        a, b = r["ci95"][n]["spearman"]
        col = COLORS.get(n, "#748997")
        ax.plot([a, b], [y, y], lw=2.2, color=col, solid_capstyle="round")
        ax.scatter(x, y, s=70, color=col, edgecolors="white", linewidths=0.9, zorder=3)
        ax.text(
            1.05,
            y,
            f"{x:.3f}",
            transform=ax.get_yaxis_transform(),
            va="center",
            color=col,
            weight="bold",
        )
    ax.set_yticks(range(len(SHOW)), [n for k, n in reversed(SHOW)])
    ax.set_ylim(-0.5, len(SHOW) - 0.5)
    ax.margins(x=0.08)
    pair.set_yticks([])
    pair.axvline(0, color="#243D4B", lw=1.15)
    pair.set_ylim(-0.4, 1.55)
    for i, (name, label) in enumerate(
        [("mlsmooth", "HL minus SVR"), ("nnlong", "HL minus MLP")]
    ):
        d = r["hl_minus"][name]
        a, b = d["ci95"]
        y = 1 - i
        x = d["delta"]
        col = COLORS[name]
        pair.plot([a, b], [y, y], lw=2.5, color=col, solid_capstyle="round")
        pair.scatter(x, y, s=70, color=col, zorder=3, edgecolors="white")
        pair.text(
            0.0,
            y + 0.26,
            label,
            transform=pair.get_yaxis_transform(),
            ha="left",
            color="#223E4D",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
        )
        pair.text(
            1.0,
            y + 0.26,
            f"{x:+.4f}",
            transform=pair.get_yaxis_transform(),
            ha="right",
            color=col,
            weight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
        )
    pair.margins(x=0.08)
    fig.text(
        0.045,
        0.063,
        "95% percentile intervals from 2,000 paired block resamples within chromosomes. Positive differences favor HL.",
        fontsize=9.5,
        color="#435F6E",
    )
    fig.savefig(OUT / "comparison.png", dpi=180, metadata={"Software": "matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    tables()
    forest()
