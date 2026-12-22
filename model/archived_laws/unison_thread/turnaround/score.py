"""Attach the held private sign to each fully specified forecast."""

from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
import json
from math import fsum, log
from pathlib import Path
import sys

import numpy as np

from .. import confirm, run, window
from ..natural_return import read as natural
from . import check, forecast, observe, prepare

HERE = prepare.HERE
PAD = 1e-7
NAMES = ("launch", "reply", "skip", "joint")


def inputs(info, tape, t):
    # Withhold all outcomes, other meter channels and future appointments.
    header, values = window.through(info, tape, t)
    return header, values


def checked(first, last, rows):
    end = max(r["t"] for r in rows)
    info, tape = inputs(*first[:2], end)
    other, copy = inputs(*last[:2], end)
    pred = forecast.predictions(info, tape, rows)
    comparison = check.predictions(other, copy, rows)
    scored = []
    for r, p, (nom, skip) in zip(rows, pred, comparison, strict=True):
        error = max(abs(nom - p["p"]), abs(skip - p["skip"]))
        if error > PAD:
            raise ArithmeticError("forecast disagreement")
        t, j = r["t"], r["j"]
        sign = int(first[2][t - 1, j])
        if abs(sign) != 1 or sign != last[2][t - 1, j]:
            raise ValueError("missing release")
        logs = {}
        for key in NAMES[:3]:
            if key == "launch" and not r["launch"]:
                continue
            a, b = p["p"], p[key]
            if sign < 0:
                a, b = 1 - a, 1 - b
            logs[key] = log(max(0, a - PAD) / (b + PAD))
        if r["launch"]:
            logs["joint"] = 2 * log(abs(1 + sign * p["d"]) - PAD) - log(
                1 + p["d2"] + PAD
            )
        scored.append(
            dict(
                **{
                    (k + "_settings" if k in ("launch", "reply") else k): r[k]
                    for k in (
                        "origin",
                        "j",
                        "t",
                        "b",
                        "launch",
                        "reply",
                        "dwell",
                        "arrival",
                    )
                },
                **p,
                error=error,
                sign=sign,
                logs=logs,
            )
        )
    return scored


def ordinary(panel, confirm_root=None):
    file = natural.HERE / "rows.json"
    item = json.loads(file.read_bytes())[panel]
    keep = [r for r in item["rows"] if r["eligible"]]
    if len(keep) != 1:
        raise ValueError("changed natural selections")
    if panel == "phase" or confirm_root is not None:
        root = run.HERE / "phase" if panel == "phase" else confirm_root
        key = item["key"]
        row = run.manifest(root)[key]
        dest = root / key
        if {f: prepare.digest(dest / f) for f in run.booking.FILES} != row["files"]:
            raise ValueError("wrong full history")
        log = json.loads((dest / "home.json").read_bytes())
        with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
            tape, book = dict(a), dict(b)
        natural.law.audit(log, tape, book)

        def load(home):
            info, meters, hands, seal = natural.law.deliver(log, tape, book, home)
            if seal not in item["receivers"] or seal["receiver"] != home:
                raise ValueError("missing station seal")
            return (*inputs(info, meters, 22), hands)

        left = load(keep[0]["j"])
        right = load(keep[0]["b"])
    else:
        root = window.VIEW
        # The validation of station copies against this export is reproduced
        # by natural_return.read using the entire delivery at A and B.
        left = right = window.read()
    if prepare.digest(root / "manifest.json") != item["manifest"]:
        raise ValueError("unverified history")
    result = checked(left, right, keep)
    return dict(source=prepare.digest(file), rows=result)


def controlled(job):
    root, seed = job
    left, right = prepare.read(seed, root)
    paths = observe.routes(left[0], left[1]["lab"])
    rows = checked(left, right, paths)
    for r, trip in zip(rows, paths, strict=True):
        r["labels"] = {
            k: trip[k]
            for k in (
                "departure",
                "arrival",
                "send",
                "back",
                "elapsed",
                "remote",
                "net",
                "overhead",
            )
        }
    return rows


def summary(rows):
    logs = {k: fsum(r["logs"][k] for r in rows) for k in NAMES}
    plus = sum(r["sign"] == 1 for r in rows)
    with localcontext() as ctx:
        ctx.prec = 50
        count = confirm.count_test([Decimal.from_float(r["p"]) for r in rows], plus)
    return dict(
        n=len(rows),
        plus=plus,
        expected=fsum(r["p"] for r in rows),
        count=count,
        max_error=max(r["error"] for r in rows),
        rms_interaction=(fsum(r["d2"] for r in rows) / len(rows)) ** 0.5,
        logs=logs,
    )


def report(root=prepare.ROOT):
    with ProcessPoolExecutor(max_workers=3) as pool:
        inputs = pool.map(controlled, [(root, s) for s in prepare.STARTS])
        cases = {prepare.key(s): r for s, r in zip(prepare.STARTS, inputs, strict=True)}
    rows = [r for group in cases.values() for r in group]
    full = summary(rows)
    if len(rows) != 8 * len(prepare.STARTS):
        raise ValueError("missing trials")
    # Each intermediate delay is min(Geom(1/2),3).
    hist = np.bincount([r["labels"]["net"] for r in rows], minlength=7)
    observed = hist[2:]
    if len(observed) != 5 or int(sum(observed)) != len(rows):
        raise ValueError("wrong delay range")
    expected = np.convolve([0.5, 0.25, 0.25], [0.5, 0.25, 0.25]) * len(rows)
    labels = [r["labels"] for r in rows]
    timing = dict(
        net_2_to_6=observed.tolist(),
        supplied=expected.tolist(),
        average={
            k: float(np.mean([z[k] for z in labels]))
            for k in ["elapsed", "remote", "net", "overhead"]
        },
        release_overhead=np.bincount([z["overhead"] for z in labels]).tolist(),
    )
    groups = {
        str(n): summary([r for r in rows if len(r["dwell"]) == n])
        for n in sorted(set(len(r["dwell"]) for r in rows))
    }
    # Appointment order differs from the increasing address order of releases.
    graph = prepare.sphere.adjacency(prepare.sphere.sphere(1).tolist())
    indices = {a: k for k, (_, _, a, _, _) in enumerate(prepare.paths(graph))}
    assigned = {"1": [], "3": []}
    for index, group in enumerate(cases.values()):
        for row in group:
            delay = 1 + 2 * ((index + indices[row["j"]]) % 2)
            if not delay <= len(row["dwell"]) <= delay + 2:
                raise ValueError("unexpected hold")
            assigned[str(delay)].append(row)
    split = {str(i + 1): summary(rows[i * 512 : (i + 1) * 512]) for i in range(2)}
    passed = {k: v > log(100 if k == "joint" else 300) for k, v in full["logs"].items()}
    return dict(
        manifest=prepare.digest(root / "manifest.json"),
        plan=prepare.digest(HERE / "PLAN.md"),
        followup=prepare.digest(HERE / "JOINT_PLAN.md"),
        full=full,
        above=passed,
        timing=timing,
        by_full_writes=groups,
        by_assigned={k: summary(batch) for k, batch in assigned.items()},
        halves=split,
        cases=cases,
    )


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "--ordinary":
        result = {
            k: ordinary(k, Path(sys.argv[2]) if len(sys.argv) > 2 else None)
            for k in natural.KEYS
        }
    else:
        result = report(Path(sys.argv[1]) if len(sys.argv) > 1 else prepare.ROOT)
    print(json.dumps(result, indent=1, allow_nan=False))
