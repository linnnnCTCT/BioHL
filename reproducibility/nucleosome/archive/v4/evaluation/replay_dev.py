"""Phase 2A: audit the author history and replay only the released development data."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from prepare import HERE, ROOT, RULE, PLAN, ARCHIVE, sha, git_file, require, start

PHASE1 = "2b0d20f1a2a4d34fed4043baf22bbf2b7365b096"
FROZEN = "8e8a2a6e786017b51445eb8b1a049d8e8ef8e11e"
CODE = "e3470941237c3aa2d137f6e16ac228cf93acf196"
PINS = {"score.py": "10d826cfa28eb7b3f7315e1de80d575a1a771a8348c7b73f1de2c23eb17fe59e",
        "test_score.py": "be8a0ec02efb0f34064337917190dad2b2cb475b0c4f7223dc6e1997183586ec",
        "selection.json": "9564fc99a82f6048f4557998f46ee46eb7b8d473e27f6b3a8f22d393cd4c1cd7"}
FAILURES = {3: "test_hinge_projection", 7: "test_cooperative_water",
            10: "test_intact_hinge", 13: "test_cooperative_water"}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode().splitlines()


def encode(obj):
    return (json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)+"\n").encode()


def verify_first_stage():
    for path in git("ls-tree", "-r", "--name-only", PHASE1, "--", "v4/evaluation"):
        require((ROOT / path).read_bytes() == git_file(PHASE1, path), path)
    require(git("rev-parse", PHASE1+"^") == [PLAN], "phase one ancestry")


def parse_manifest(blob):
    result = {}
    for line in blob.decode().splitlines():
        key, name = line.split()
        require(re.fullmatch(r"[a-f0-9]{64}", key) and name not in result, "manifest")
        result[name] = key
    return result


def history():
    verify_first_stage()
    for path, digest in PINS.items():
        require(sha(git_file(FROZEN, path)) == digest, path)
    sel = json.loads(git_file(FROZEN, "selection.json"))
    rows = sel["rounds"]
    commits = git("log", "--reverse", "--format=%H%x09%P%x09%ct%x09%s", FROZEN)
    require(len(commits) == 94 and len(rows) == 31, "history length")
    prev, timestamp = "", 0
    for j, line in enumerate(commits):
        key, parents, stamp, title = line.split("\t", 3)
        require(parents == prev and int(stamp) >= timestamp, "linear ordered history")
        prev, timestamp = key, int(stamp)
        if j == 93:
            require(key == FROZEN, "freeze")
            break
        n, stage = divmod(j, 3)
        stage = ("plan", "code", "result")[stage]
        row = rows[n]
        when = datetime.fromtimestamp(timestamp, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        require(title.startswith(f"{n:02} {stage} | ") and row["round"] == n
                and row["commits"][stage] == key and row["utc"][stage] == when, "stages")
    manifest = parse_manifest(git_file(FROZEN, "SHA256SUMS"))
    files = set(git("ls-tree", "-r", "--name-only", FROZEN))
    require(set(manifest) == files-{"SHA256SUMS"}, "freeze manifest coverage")
    for file, expected in manifest.items():
        require(sha(git_file(FROZEN, file)) == expected, file)
    for file in ("score.py", "test_score.py", "PRIOR.md"):
        require(git_file(RULE, file) == git_file(FROZEN, "original/"+file)
                == git_file(rows[0]["commits"]["code"], file), "zero-label baseline")
    for file in ("score.py", "test_score.py"):
        require(git_file(CODE, file) == git_file(FROZEN, file), "winner changed")
    require(sel["selected_round"] == 28 and sel["code_commit"] == CODE
            and rows[28]["commits"]["code"] == CODE and sel["sha256"] == rows[28]["sha256"],
            "winner identity")
    require(len({r["sha256"]["score.py"] for r in rows}) == 31, "duplicate rules")
    return sel


def diff(a, b):
    return set(git("diff", "--name-only", a, b))


def inspect(row, rows):
    n = row["round"]
    prefix = f"rounds/{n:02}/"
    pl, code, result = (row["commits"][k] for k in ("plan", "code", "result"))
    plan = git_file(pl, prefix+"plan.md").decode()
    require(plan.splitlines()[0].endswith(row["mechanism"]), "mechanism")
    if n:
        parent = row["parent"]
        require(0 <= parent < n and f"机制父轮 {parent:02}" in plan
                and rows[parent]["commits"]["code"] in plan, "mechanism parent")
        require(diff(pl+"^", pl) == {prefix+"plan.md"}, "changed with plan")
    else:
        require(row["parent"] is None, "baseline parent")
    changed = diff(pl, code)
    regular = {"score.py", "test_score.py", prefix+"source.sha256", prefix+"tests.txt"}
    optional = {prefix+"implementation.md"} | set(row["failed_checks"])
    if n == 0:
        regular.add("PRIOR.md")
    require(regular <= changed <= regular | optional, "pre-feedback code files")
    require(not set(git("ls-tree", "-r", "--name-only", code, "--", prefix)) &
            {prefix+t for t in ("metrics.json", "diagnostics.txt", "decision.md", "matched.txt")},
            "metrics present early")
    required = {prefix+t for t in ("metrics.json", "diagnostics.txt", "decision.md")}
    other = {prefix+"matched.txt"} | {0: {"diagnose.py"}, 6: {"compare.py"}}.get(n, set())
    require(required <= diff(code, result) <= required | other, "unexpected result edits")
    require(not git("diff", "--name-only", result, FROZEN, "--", prefix)
            and git_file(result, prefix+"decision.md").strip(), "changed or missing record")
    require(row["sha256"] == parse_manifest(git_file(code, prefix+"source.sha256")), "code pin")
    source = {k: git_file(code, k) for k in ("score.py", "test_score.py")}
    require({k: sha(v) for k, v in source.items()} == row["sha256"], "source")
    tree = ast.parse(source["score.py"])
    imports = [ast.unparse(s) for s in ast.walk(tree) if isinstance(s, (ast.Import, ast.ImportFrom))]
    require(sorted(imports) == ["import argparse", "import math"], "rule imports")
    require(not any(isinstance(t, ast.Constant) and isinstance(t.value, str)
                    and re.search(r"[ACGT]{18}", t.value) for t in ast.walk(tree)), "DNA literal")
    require(not any(isinstance(t, ast.Call) and ast.unparse(t.func) in
                    {"eval", "exec", "open", "__import__", "input", "compile", "globals"}
                    for t in ast.walk(tree)), "unexpected call")
    failed = row["failed_checks"]
    require(len(failed) == int(n in FAILURES), "failure count")
    if failed:
        log = git_file(code, failed[0]).decode()
        require(f"FAIL: {FAILURES[n]} " in log and "FAILED (failures=1)" in log
                and git_file(code, prefix+"implementation.md").strip(), "failure explanation")
    return source


def run_test(cmd, cwd):
    return subprocess.check_output([sys.executable, "-E", "-S", "-B", *cmd], cwd=cwd,
                                   stderr=subprocess.STDOUT)


def replay(row, files, shared):
    n = row["round"]
    prefix = f"rounds/{n:02}/"
    with TemporaryDirectory(dir=shared) as tmp:
        tmp = Path(tmp)
        for name, body in files.items():
            (tmp / name).write_bytes(body)
        tests = run_test(["-m", "unittest", "-v", "test_score"], tmp).decode()
        recorded = git_file(FROZEN, prefix+"tests.txt").decode()
        require(tests.strip().endswith("OK") and f'Ran {row["synthetic_tests"]} tests' in tests
                and tests.split("Ran ")[0] == recorded.split("Ran ")[0], "synthetic replay")
        if n == 28:
            (tmp/"check_release.py").write_bytes(git_file(FROZEN, "check_release.py"))
            require(run_test(["check_release.py"], tmp) == git_file(FROZEN, "release_checks.txt"),
                    "winner API and CLI")
        metrics = run_test([str(shared/"evaluate.py"), "score.py", "--residuals", "private.tsv"], tmp)
        require(metrics == git_file(FROZEN, prefix+"metrics.json"), f"{n} dev metrics")
        record = json.loads(metrics)
        require(record["rule_sha256"] == row["sha256"]["score.py"] and record["n"] == 1849,
                "replayed inputs")
        require(all(record[k] == row[k] for k in ("spearman", "pearson", "rmse_raw")) and
                record["spearman"].hex() == row["spearman_hex"] and
                all(record[k]["concordance"] == row[k] for k in ("same_gc", "same_acgt_rc")),
                "selection metrics")
        matched = prefix+"matched.txt" in git("ls-tree", "-r", "--name-only", FROZEN, "--", prefix)
        for script, log in [("diagnose.py", "diagnostics.txt"), ("compare.py", "matched.txt")]:
            if not matched and script == "compare.py":
                continue
            (tmp/script).write_bytes(git_file(FROZEN, script))
            output = run_test([script, str(shared/"dev.tsv"), "private.tsv"], tmp)
            require(output == git_file(FROZEN, prefix+log), f"{n} {script} diagnostics")
        return dict(round=n, parent=row["parent"], tests=row["synthetic_tests"],
                    dev_output_sha256=sha(metrics), rho=record["spearman"],
                    prediction_sha256=record["prediction_sha256"], matched_log=matched)


def audit(jobs):
    sel = history()
    rows = sel["rounds"]
    snapshots = [inspect(row, rows) for row in rows]
    lock = json.loads((HERE/"dev.lock.json").read_bytes())
    archive = Path(ARCHIVE)
    require(sha(archive.read_bytes()) == lock["archive"]["zip_sha256"], "ZIP checksum")
    records = []
    with TemporaryDirectory(dir=Path.cwd()) as td:
        shared = Path(td)
        with ZipFile(archive) as z:
            for file, digest in lock["archive"]["members"].items():
                raw = z.read(file)
                require(sha(raw) == digest, file)
                (shared/file).write_bytes(raw)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            tasks = [pool.submit(replay, r, src, shared) for r, src in zip(rows, snapshots, strict=True)]
            for ticket in as_completed(tasks):
                item = ticket.result()
                print("Verified development round", item["round"], file=sys.stderr, flush=True)
                records.append(item)
    records.sort(key=lambda d: d["round"])
    best = max(records, key=lambda d: d["rho"])
    require(best["round"] == 28 and best["rho"] == sel["spearman"] and
            best["rho"]-records[0]["rho"] == sel["improvement"], "winner mismatch")
    return dict(freeze=FROZEN, winning_code=CODE, selection_sha256=PINS["selection.json"],
                history_commits=94, mechanism_attempts=30, valid_dev_evaluations=len(records),
                distinct_sources=31, failed_initial_synthetic=FAILURES,
                final_synthetic_passes=sum(r["tests"] for r in records),
                strict_record_rounds=[j for j in range(1, len(records))
                                      if records[j]["rho"] > max(i["rho"] for i in records[:j])],
                comparisons_replayed=sum(i["matched_log"] for i in records),
                selected_round=best["round"], results=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_dir", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    start(args.private_dir)
    payload = encode(audit(args.jobs))
    Path("author-verified.json").write_bytes(payload)
    print(sha(payload))
