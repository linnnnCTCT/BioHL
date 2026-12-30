"""Rebuild aggregate tables and the development curve from immutable score logs."""

from search import records, read, save
import csv
from pathlib import Path


def table(path, rows):
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compact(r):
    values = {
        name + "_" + k: r[name][k]
        for name in ("dev", "cv")
        for k in ("rho", "pearson", "rmse")
    }
    return dict(S=r["S"], **values)


def ledger(rows):
    output = []
    for r in rows:
        rec = dict(
            id=r["id"],
            role="search" if int(r["id"][:2]) else "reference",
            **r["spec"],
            **compact(r),
        )
        for index, part in enumerate(r["folds"]):
            for k, v in part.items():
                rec[f"fold{index}_{k}"] = v
        for k in ("ncols", "scalars", "nbytes", "peak_kib", "started", "finished"):
            rec[k] = r[k]
        for part, cost in r["resources"].items():
            for clock, value in cost.items():
                rec[f"{part}_{clock}_s"] = value
        rec["fit_with_features_s"] = rec["fit_wall_s"] + rec["train_features_wall_s"]
        rec["dev_with_features_s"] = rec["predict_wall_s"] + rec["dev_features_wall_s"]
        rec["dev_us_per_row"] = 1e6 * rec["dev_with_features_s"] / 1849
        rec["ledger_file"] = "logs/" + r["id"] + ".json"
        output.append(rec)
    table("ledger.csv", output)


def curves(rows):
    byid = {r["id"]: r for r in rows}
    points = []
    for i in range(1, 31):
        note = read(f"logs/r{i:02d}.json")
        best = byid[note["best"]]
        winner = byid[note["leader"]]
        points.append(
            dict(
                **note,
                **compact(best),
                leader_dev=winner["dev"]["rho"],
                leader_cv=winner["cv"]["rho"],
                scalars=best["scalars"],
            )
        )
    table("rounds.csv", points)

    def x(i):
        return 84 + 31 * i

    def y(score):
        return 452 - 2100 * (score - 0.35)

    svg = [
        """<svg viewBox="0 0 1080 540" width="1080" height="540" xmlns="http://www.w3.org/2000/svg" font-family="system-ui,sans-serif" fill="#163249">
<title>Yeast binding propensity · phase two search A</title>
<desc>Spearman correlations for all candidate programs. Colored curves connect the round winners under the predeclared composite score. Diamonds show the running best composite.</desc>
<rect width="1080" height="540" fill="#f7f9fc"/>
<text x="40" y="39" font-weight="700" font-size="23">Thirty adaptive rounds · yeast 150 nt</text>
<text x="40" y="66" font-size="15">Three policies per round. Lines follow each round’s winner. Development is reused.</text>"""
    ]
    for xpos, color, label in [
        (42, "#086e67", "Development ρ"),
        (252, "#a94b15", "Training CV ρ"),
        (464, "#304670", "Running best S"),
        (707, "#acbccc", "All candidate dev ρ"),
    ]:
        svg.append(
            f'<circle cx="{xpos + 6}" cy="94" r="5" fill="{color}"/><text x="{xpos + 20}" y="99" font-size="15">{label}</text>'
        )
    for tick in (0.35, 0.375, 0.4, 0.425, 0.45, 0.475, 0.5):
        h = y(tick)
        svg.append(
            f'<path d="M72 {h}H1008" stroke="#dae3ed"/><text text-anchor="end" x="65" y="{h + 5}" font-size="13">{tick:.3f}</text>'
        )
    for i in range(30):
        svg.append(
            f'<text x="{x(i)}" y="476" font-size="13" text-anchor="middle">{i + 1}</text>'
        )
    for r in rows:
        if int(r["id"][:2]):
            cx = x(int(r["id"][:2]) - 1)
            svg.append(
                f'<circle cx="{cx}" cy="{y(r["dev"]["rho"]):.2f}" r="3.5" fill="#acbccc"/>'
            )
    for key, color in [
        ("dev_rho", "#086e67"),
        ("cv_rho", "#a94b15"),
        ("leader_S", "#304670"),
    ]:
        coords = [(x(i), y(pt[key])) for i, pt in enumerate(points)]
        poly = " ".join(f"{a},{b:.2f}" for a, b in coords)
        svg.append(
            f'<polyline points="{poly}" stroke="{color}" fill="none" stroke-width="2.6" stroke-linejoin="round"/>'
        )
        for a, b in coords:
            if key == "leader_S":
                svg.append(f'<path d="M{a} {b:.2f}m-4 0l4 4 4-4-4-4Z" fill="{color}"/>')
            else:
                svg.append(f'<circle cx="{a}" cy="{b:.2f}" r="3.2" fill="{color}"/>')
        svg.append(
            f'<text fill="{color}" x="1000" y="{coords[-1][1] + 5:.2f}" font-size="15" font-weight="600">{points[-1][key]:.4f}</text>'
        )
    svg.append(
        '<text x="40" y="519" font-size="14">Round number   ·   S = ½ development ρ + ½ mean of three held-out chromosome fold correlations</text></svg>'
    )
    Path("learning.svg").write_text("\n".join(svg) + "\n")


def main():
    rows = records()
    ledger(rows)
    curves(rows)
    diag = read("ablation.json")
    table(
        "ablation.csv",
        [
            dict(
                removal=k,
                **compact(v),
                change_from_family_parent=v["S"]
                - diag["prior" if k.startswith("prior") else "full"]["S"],
            )
            for k, v in diag.items()
        ],
    )
    info = {}
    for label, subset in [("references", rows[:4]), ("search", rows[4:])]:
        cpu = {
            key: sum(r["resources"][key]["cpu"] for r in subset)
            for key in subset[0]["resources"]
        }
        info[label] = dict(
            count=len(subset),
            peak_worker_kib=max(r["peak_kib"] for r in subset),
            worker_cpu_by_stage_s=cpu,
            worker_cpu_total_s=sum(cpu.values()),
        )
    info.update(
        elapsed_to_selection_s=read("logs/r30.json")["agent_seconds"],
        round_entries_wall_s=sum(
            read(f"logs/r{i:02d}.json")["round_wall"] for i in range(1, 31)
        ),
        failed=len(list(Path("logs").glob("failed-*.json"))),
    )
    save("costs.json", info)


if __name__ == "__main__":
    main()
