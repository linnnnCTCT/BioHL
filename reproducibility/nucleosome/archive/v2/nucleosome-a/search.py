"""Append-only local search. Workers use independent single-threaded CPU processes."""

import os

for key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[key] = "1"
import concurrent.futures, dataclasses, datetime, hashlib, importlib, json, pickle, resource, sys, time, traceback
from pathlib import Path
from metrics import cohort, assign, scores, combine, order
from learn import train, predict


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, record):
    path = Path(path)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def read(path):
    return json.loads(Path(path).read_text())


def program(num):
    return importlib.import_module(f"rounds.r{num:02d}")


def spec_for(key):
    return program(int(key[:2])).specs[ord(key[2]) - 97]


def costs(f, *args):
    start = time.perf_counter(), time.process_time()
    ans = f(*args)
    return ans, dict(
        wall=time.perf_counter() - start[0], cpu=time.process_time() - start[1]
    )


def nested(sp, x, y, p, ids):
    result = []
    for k in range(3):
        tr = ids != k
        model, _ = train(sp, x[tr], y[tr], p)
        result.append(scores(y[~tr], predict(sp, model, x[~tr])))
    return result


def measure(key, version):
    record = dict(id=key, started=stamp(), code=version)
    try:
        sp = spec_for(key)
        record["spec"] = dataclasses.asdict(sp)
        seq, chrom, y = cohort("train")
        unseen, _, target = cohort("dev")
        (x, p), build = costs(sp.design, seq)
        (model, n), fit = costs(train, sp, x, y, p)
        (u, _), encode = costs(sp.design, unseen)
        pred, apply = costs(predict, sp, model, u)
        dev = scores(target, pred)
        ids = assign(chrom)
        folds, cv = costs(nested, sp, x, y, p, ids)
        record.update(
            **combine(folds, dev),
            ncols=x.shape[1],
            scalars=int(n),
            nbytes=len(pickle.dumps(model, protocol=5)),
            peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            resources=dict(
                train_features=build,
                fit=fit,
                dev_features=encode,
                predict=apply,
                cv_fit_predict=cv,
            ),
        )
    except Exception as e:
        traceback.print_exc()
        record["error"] = type(e).__name__
    record.update(finished=stamp())
    return record


def brief(rec):
    if "error" in rec:
        print(rec["id"], rec["error"])
        return
    print(
        "%s  S %.6f | CV %.6f %s | dev %.6f r %.4f err %.4f | %d | %s"
        % (
            rec["id"],
            rec["S"],
            rec["cv"]["rho"],
            ",".join("%.3f" % i["rho"] for i in rec["folds"]),
            rec["dev"]["rho"],
            rec["dev"]["pearson"],
            rec["dev"]["rmse"],
            rec["scalars"],
            rec["spec"]["idea"],
        ),
        flush=True,
    )


def records():
    return [
        read(p) for p in sorted(Path("logs").glob("??[a-z].json")) if "S" in read(p)
    ]


def run(num):
    before = time.perf_counter()
    start = Path("local/start")
    if not start.exists():
        start.write_text(str(int(time.time())))
    reg = program(num)
    if num > 30 or num < 0 or (num and len(reg.specs) != 3):
        raise ValueError("Round budget")
    if num and not Path(f"logs/r{num - 1:02d}.json").exists():
        raise ValueError("Missing previous round")
    code = {
        k: digest(k)
        for k in (
            "learn.py",
            "features.py",
            "metrics.py",
            "data-lock.json",
            "PROTOCOL.md",
            "search.py",
            f"rounds/r{num:02d}.py",
        )
    }
    if num and any(
        code[k] != read("logs/00a.json")["code"][k]
        for k in ("metrics.py", "PROTOCOL.md", "data-lock.json")
    ):
        raise ValueError("Lock changed")
    keys = [f"{num:02d}" + chr(97 + i) for i in range(len(reg.specs))]
    state = "local/progress.json"
    save(state, dict(round=num, pending=keys, plan=reg.plan, code=code))
    todo = []
    results = []
    for key in keys:
        path = Path("logs", key + ".json")
        if path.exists():
            entry = read(path)
            if entry["spec"] != dataclasses.asdict(spec_for(key)) or any(
                code[k] != entry["code"][k]
                for k in (
                    "metrics.py",
                    "PROTOCOL.md",
                    "data-lock.json",
                    f"rounds/r{num:02d}.py",
                )
            ):
                raise ValueError("Existing candidate code differs")
            brief(entry)
            results.append(entry)
        else:
            todo.append(key)
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=3, max_tasks_per_child=1
    ) as pool:
        futures = {pool.submit(measure, key, code) for key in todo}
        for future in concurrent.futures.as_completed(futures):
            rec = future.result()
            key = rec["id"]
            if "error" in rec:
                save("logs/failed-" + key + "-" + str(time.time_ns()) + ".json", rec)
                brief(rec)
                continue
            save("logs/" + key + ".json", rec)
            todo.remove(key)
            save(state, dict(round=num, pending=todo, plan=reg.plan, code=code))
            brief(rec)
            results.append(rec)
    if todo:
        raise RuntimeError("Repair failed run")
    best = min(results, key=order)
    active = [
        r for r in records() if not r["id"].startswith("00") and int(r["id"][:2]) <= num
    ]
    winner = min(active, key=order) if active else best
    high = -2
    since = 0
    for i in range(1, num + 1):
        val = max(r["S"] for r in active if int(r["id"][:2]) == i)
        if val >= high + 0.001:
            high = val
            since = 0
        else:
            since += 1
    path = Path(f"logs/r{num:02d}.json")
    if not path.exists():
        save(
            path,
            dict(
                plan=reg.plan,
                round=num,
                best=best["id"],
                best_S=best["S"],
                leader=winner["id"],
                leader_S=winner["S"],
                stale=since,
                round_wall=time.perf_counter() - before,
                agent_seconds=time.time() - float(start.read_text()),
                finished=stamp(),
            ),
        )
    print(
        "Leader %s %.6f | plateau %d | %.1fs"
        % (winner["id"], winner["S"], since, time.perf_counter() - before)
    )
    save(
        state,
        dict(
            completed=num,
            next="Record decision, then design next hypothesis",
            leader=winner["id"],
            code=code,
        ),
    )


if __name__ == "__main__":
    run(int(sys.argv[1]))
