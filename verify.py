"""Validate BioHL aggregate tables, both front pages and development curves."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import runpy
import subprocess

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
REVISION = "95fb10b57042037abc42383daf4f50d9159b0987"

# Each overview row is tied to a specific panel, method, reference and metric.
# Each displayed cell is tied to an explicit archived result. Where one row
# includes separate historical searches, match the corresponding source panel.
ROWS = [
    ("dna/array-melt", "array_melt_test", "dG37_MAE", (
        ("Ridge regression",), ("array_melt_energy:Stem context model",),
        ("Archived GNN", "array_melt_energy:Rich refit"))),
    ("dna/mfass", "mfass_test", "AP", (
        ("Fitted splice classifier",), (), ("AlphaGenome 1",))),
    ("dna/nucleosome", "nucleosome_sequencing", "spearman", (
        ("Regression ensemble",), ("nucleosome_rules:Revised physical rule",),
        ("Same-feature ridge",))),
    ("protein/megascale", "megascale_single", "median_protein_spearman", (
        ("Fitted sequence predictor",), ("Stability rules",),
        ("Sequence-only trees", "Structure-assisted trees"))),
    ("protein/megascale", "megascale_double", "interaction_MAE", (
        ("Fitted interaction model",), ("Competition rules",),
        ("Separate trees", "Training median"))),
    ("protein/secondary-structure", "secondary_structure", "protein_equal_Q3", (
        (), ("Revised structure rules",), ("CNN", "Initial structure rules"))),
    ("rna/eternabench", "reactivity", "direction", (
        (), ("Revised reactivity rules",), ("Initial reactivity rules", "Calibrated EternaFold B"))),
]
PAGES = ("README.md", "README.zh-CN.md")
LOCO = ("Sequence ensemble", "Splice competition model")
PROBES = ("CLS", "Mul")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (DATA / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if name.endswith(".tsv") else ","))


def sources(archive):
    refs = {}
    checked = 0
    for row in read("sources.tsv"):
        key = row["source"]
        require(key not in refs and key, f"Duplicate or empty source {key}")
        refs[key] = row
        digest = row["sha256"]
        require(re.fullmatch(r"[0-9a-f]{64}", digest), f"Bad digest for {key}")
        if row["origin"] == "cloud":
            require(row["digest_status"] in {"reported", "checked"}, key)
            continue
        require(row["origin"] == "git" and row["revision_or_date"] == REVISION, key)
        require(row["digest_status"] == "checked", key)
        if archive:
            obj = REVISION + ":" + row["file"]
            blob = subprocess.check_output(["git", "-C", str(archive), "cat-file", "blob", obj])
            require(hashlib.sha256(blob).hexdigest() == digest, f"Source mismatch: {obj}")
            if key == "array_check":
                counts = json.loads(blob)
                split = tuple(counts[k] for k in ("fit_total", "dev_rows_each", "blind_rows_each"))
                require(split == (24979, 1315, 1438), "Unexpected original paper split")
            checked += 1
    if archive:
        print(f"Verified {checked} Git source blobs at {REVISION}.")
    return refs


def check_data(refs):
    scores, designs = {}, {}
    for r in read("scores.csv"):
        panel, metric = r["panel"], r["metric"]
        key = (panel, metric, r["method"])
        require(key not in scores and r["source"] in refs, str(key))
        n, value = int(r["n"]), float(r["value"])
        require(n > 0 and math.isfinite(value) and r["unit"], str(key))
        direction = "lower" if metric.endswith("MAE") else "higher"
        require(r["better"] == direction, str(key))
        design = (n, r["unit"], direction)
        require(designs.setdefault(key[:2], design) == design, f"Mixed units: {key}")
        if direction == "lower":
            require(value >= 0, str(key))
        elif metric == "correct_sign_count":
            require(0 <= value <= n and value.is_integer(), str(key))
        else:
            require((-1 if "spearman" in metric or "pearson" in metric else 0) <= value <= 1, str(key))
        scores[key] = value

    paper = {"array_melt_test": 1438, "array_melt_pairs": 182,
             "array_melt_dev": 1315, "array_melt_energy": 1438}
    am = {p: d[0] for (p, _), d in designs.items() if p.startswith("array_melt_")}
    require(am == paper, "Unexpected Array Melt split or subset")
    require({m for p, _, m in scores if p == "mfass_test"} ==
            {"Fitted splice classifier", "AlphaGenome 1", "All tied"}, "Unexpected MFASS test method")
    require(abs(scores["mfass_test", "AP", "All tied"] - 381 / 9275) < 1e-12, "MFASS prevalence")
    for scope, count in (("holdout", 7345), ("loco_holdout", 7345), ("loco", 27733)):
        for mode in ("logistic", "native"):
            panel = f"mfass_{scope}_{mode}"
            for metric in ("pooled_AP", "pooled_trapezoid_AUPRC"):
                require(designs[panel, metric][:2] == (count, "variants"), panel)
                require({m for p, k, m in scores if (p, k) == (panel, metric)} == set(LOCO), panel)
    aliases = read("methods.csv")
    current = {(r["panel"], r["method"]) for r in aliases}
    original = {(r["archive_panel"], r["archive_method"]) for r in aliases}
    require(len(current) == len(original) == len(aliases), "Ambiguous method name")
    require(current == {(p, m) for p, _, m in scores}, "Method index does not cover scores")
    contrasts = set()
    for row in read("paired.csv"):
        key = tuple(row[k] for k in ("panel", "metric", "left", "right"))
        require(key not in contrasts and row["source"] in refs, str(key))
        contrasts.add(key)
        require(row["resampling_unit"] and "Archived GNN" not in key, str(key))
        delta, lo, hi = (float(row[k]) for k in ("delta", "lo95", "hi95"))
        observed = scores[key[:3]] - scores[key[:2] + (key[3],)]
        # Some cloud contrasts are printed to five decimal places.
        tol = 5.01e-6 if row["source"] in {"single_intervals", "energy_intervals"} else 1e-9
        require(abs(delta - observed) <= tol, f"Bad difference: {key}")
        require(math.isfinite(lo) and math.isfinite(hi) and lo <= hi, f"Bad bounds: {key}")
    print(f"Checked {len(scores)} scores, {len(contrasts)} contrasts and {len(refs)} source entries.")
    return scores, designs


def references(scores):
    values = {}
    protocols = {
        "Array Melt": (1438, "hairpins", "dG37_MAE", "historical_point"),
        "MegaScale": (28, "proteins", "median_protein_spearman", "protein_names_only"),
        "MFASS": (28972, "variants", "AUPRC", "different_cohort"),
    }
    for r in read("references.csv"):
        key = r["benchmark"], r["model"], r["readout"]
        require(key not in values and all(r.values()) and r["url"].startswith("https://"), str(key))
        expected = protocols[key[0]]
        if key == ("MFASS", "AlphaGenome 1", "archived outputs"):
            expected = (9275, "variants", "AP", "matched_rescore")
        elif key[0] == "MFASS":
            require(key[2] in PROBES and r["url"].endswith("2611.00241v1#A2.T6"), str(key))
            require(0 <= float(r["value"]) <= 1, str(key))
        require((int(r["n"]), r["unit"], r["metric"], r["comparison"]) == expected, str(key))
        values[key] = r["value"]
    for key, score in [
        (("Array Melt", "GNN", "archive"), ("array_melt_test", "dG37_MAE", "Archived GNN")),
        (("MFASS", "AlphaGenome 1", "archived outputs"), ("mfass_test", "AP", "AlphaGenome 1")),
    ]:
        require(float(values[key]) == scores[score], str(key))
    print(f"Checked {len(values)} baseline records and {len(read('methods.csv'))} method mappings.")
    return values


def table_rows(body):
    return [[s.strip() for s in line.strip("|").split("|")]
            for line in body.splitlines() if line.startswith("|") and line.endswith("|")]


def check_pages(scores, designs):
    refs = references(scores)
    ridge = scores["array_melt_test", "dG37_MAE", "Ridge regression"]
    gnn = scores["array_melt_test", "dG37_MAE", "Archived GNN"]
    context = scores["array_melt_energy", "dG37_MAE", "Stem context model"]
    refit = scores["array_melt_energy", "dG37_MAE", "Rich refit"]
    published = float(refs["Array Melt", "Rich", "paper"])
    expected = [f"{1-ridge/gnn:.2%}", f"{1-context/refit:.1%}", f"{1-context/published:.0%}",
                f"{context:.4f}", f"{context-refit:.4f}".replace("-", "−")]
    for method in ("Initial open-ended rule", "Ridge regression"):
        expected.append(f'{scores["array_melt_pairs", "direction", method]:.1%}')
    for model in ("ESM", "FT-ESM", "SPURS"):
        expected.append(refs["MegaScale", model, "per-protein median"])
    for name in PAGES:
        body = (ROOT / name).read_text(encoding="utf-8")
        rows = table_rows(body)
        bench = [r for r in rows if len(r) == 7 and "](results/" in r[1]]
        require(len(bench) == len(ROWS), f"{name}: expected seven results")
        for row, (slug, panel, metric, groups) in zip(bench, ROWS):
            domain, link, size, title, *cells = row
            n, _, better = designs[panel, metric]
            require(f"(results/{slug}.md" in link and size.split()[0] == f"{n:,}", name + link)
            expected_domain = slug.split("/")[0]
            if name == PAGES[1] and expected_domain == "protein":
                expected_domain = "蛋白"
            require(domain.lower() == expected_domain, link)
            require(title.endswith("↑" if better == "higher" else "↓"), name + title)
            fmt = ".2%" if metric in {"protein_equal_Q3", "direction"} else ".4f"
            def resolve(spec):
                p, m = spec.split(":", 1) if ":" in spec else (panel, spec)
                return scores[p, metric, m], m
            winner = (max if better == "higher" else min)(
                resolve(spec)[0] for group in groups for spec in group)
            for cell, group in zip(cells, groups):
                if not group:
                    require(cell == "—", name + link + ": untested")
                    continue
                fields = cell.split("<br>")
                require(len(fields) == 2 * len(group), name + link + ": column shape")
                for i, spec in enumerate(group):
                    value, model = resolve(spec)
                    expected_cell = format(value, fmt)
                    if value == winner:
                        expected_cell = "**" + expected_cell + "**"
                    require(fields[2*i] == expected_cell, f"{name}: {model} value/bold")
                    if name == PAGES[0]:
                        require(model.lower() in fields[2*i+1].lower(), name + model)
        for method, en, cn in zip(LOCO, ("Open-ended HL", "Mechanism-driven HL"),
                                  ("开放式算法探索", "机制驱动建模")):
            label = en if name == PAGES[0] else cn
            value = f'{scores["mfass_loco_native", "pooled_trapezoid_AUPRC", method]:.4f}'
            actual = [[r[1].strip("*")] for r in rows if len(r) == 2 and r[0].startswith(label)]
            require(actual == [[value]], name + method)
            row = next(r for r in rows if len(r) == 2 and r[0].startswith(label))
            require(row[1].startswith("**") == (method == LOCO[0]), name + method + ": bold")
        for token in expected + ["Open-ended HL", "Mechanism-driven HL", "1,239", "28,972", "27,733"]:
            require(token in body, f"{name}: missing {token}")

    splice = "results/dna/mfass.md"
    for name in (*PAGES, splice):
        rows = table_rows((ROOT / name).read_text(encoding="utf-8"))
        models = {m for b, m, p in refs if b == "MFASS" and p in PROBES}
        require(len(models) == 9, "Incomplete MFASS comparison")
        for model in models:
            if name in PAGES:
                actual = [[r[0], r[1].strip("*")] for r in rows if len(r) == 2 and r[0] == model]
                expected_row = [model, refs["MFASS", model, "CLS"]]
                require(actual == [expected_row], f"{name}: check published scores for {model}")
                row = next(r for r in rows if len(r) == 2 and r[0] == model)
                require(row[1].startswith("**") == (model == "AlphaGenome + DP-JEPA (CLIP)"),
                        f"{name}: check published bold for {model}")
            else:
                expected_row = [model] + [refs["MFASS", model, p] for p in PROBES]
                require(rows.count(expected_row) == 1, f"{name}: check published scores for {model}")
    protein = table_rows((ROOT / "results/protein/megascale.md").read_text(encoding="utf-8"))
    for (benchmark, model, _), val in refs.items():
        if benchmark == "MegaScale":
            require(any(r[0] == model and r[-1] == val for r in protein), model)
    array = table_rows((ROOT / "results/dna/array-melt.md").read_text(encoding="utf-8"))
    for label in ("Coarse counts", "Local context", "Full context"):
        row = next(r for r in array if r[0] == label)
        targets = ("Direct", "Thermodynamic targets", "Structure-dependent targets")
        require(row[2:] == [f'{scores["array_melt_dev", "dG37_MAE", label+" / "+t]:.5f}'
                           for t in targets], label)
    print(f"Both overviews match. Ridge regression vs. the archived GNN: {1-ridge/gnn:.2%} lower MAE.")


def check_links_and_figures():
    docs = [*ROOT.glob("*.md"), *ROOT.glob("results/**/*.md"), *DATA.glob("*.md")]
    for doc in docs:
        body = doc.read_text(encoding="utf-8")
        for href in re.findall(r"\]\(([^)]+)\)", body):
            if href.startswith("https://"):
                continue
            local, _, anchor = href.partition("#")
            path = (doc.parent / local).resolve() if local else doc
            require(ROOT in path.parents and path.is_file(), f"{doc.name}: bad link {href}")
            if anchor:
                headings = re.findall(r"^#+ (.*)$", path.read_text(encoding="utf-8"), re.M)
                ids = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                require(anchor in ids, f"{doc.name}: bad anchor {href}")
    draw = runpy.run_path(str(ROOT / "figures/draw.py"))["all_figures"]
    figures = dict(draw())
    figures.update(runpy.run_path(str(ROOT / "figures/overview.py"))["all_figures"]())
    for filename, svg in figures.items():
        image = ROOT / "figures" / filename
        require(image.read_text(encoding="utf-8") == svg, f"Outdated figure: {image}")
    for name, lang in zip(PAGES, ("en", "zh")):
        body = (ROOT / name).read_text(encoding="utf-8")
        intro = body.split("\n\n")[1]
        require("https://trinkle23897.github.io/learning-beyond-gradients/" in intro and
                "https://github.com/Open-SSI/life.zip" in intro, f"{name}: missing attribution")
        require(f"](figures/biohl-overview-{lang}.svg)" in body, f"{name}: overview figure")
        for topic, slug in (("Array Melt", "array-melt"), ("MFASS", "mfass")):
            section = body.split("## " + topic + " · ", 1)[1].split("\n## ", 1)[0]
            chart = f"{slug}-iterations-{lang}.svg"
            require(chart in figures and f"](figures/{chart})" in section, f"{name}: {chart}")
    print(f"Verified four development ledgers, {len(figures)} figures and links in {len(docs)} Markdown files.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Optional local copy of the original Git repository")
    args = parser.parse_args()
    refs = sources(args.source)
    check_pages(*check_data(refs))
    check_links_and_figures()
    remaining = {f"data/{name}" for name in ("scores.csv", "paired.csv", "methods.csv", "references.csv", "sources.tsv")}
    for line in (DATA / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        require(name in remaining, f"Unexpected or duplicate checksum: {name}")
        remaining.remove(name)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, f"Changed file: {name}")
    require(not remaining, f"Missing checksums: {remaining}")
    print("Aggregate checks passed. No individual records or model predictions were loaded.")


if __name__ == "__main__":
    main()
