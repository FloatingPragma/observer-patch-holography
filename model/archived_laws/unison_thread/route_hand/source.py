"""Separate the gain contribution to the link change between two crossings."""

import json
from math import log
from pathlib import Path
import sys
import numpy as np

from . import collect, forecast, score, read
from ...chime import sphere

FILE = collect.HERE / "source.json"
PLAN = collect.HERE / "SOURCE_PLAN.md"


def integral(row, words, lab):
    a, b = row["cut"]
    t1, e, i, j = row["moves"][a]
    t2, ee, u, v = row["moves"][b]
    if b != a + 1 or (ee, u, v) != (e, j, i):
        raise ValueError("wrong reversal")
    # g is the gain of the home departed on the second crossing.
    # Its sign already implements the orientation of the link.
    total = 0
    accumulated = 0
    check = 0
    for k in range(1, t2):
        s = int(np.flatnonzero(lab[k - 1, u] == v).item())
        r = int(np.flatnonzero(lab[k - 1, v] == u).item())
        w = int(words[u, k - 1, s])
        z = int(words[v, k - 1, r])
        total += (t2 - max(k, t1)) * (w // 3 % 3 - w // 27)
        accumulated += z // 27 - z // 3 % 3
        if k >= t1:
            check += accumulated
    if total != check:
        raise ValueError("gain discrepancy")
    row.update(gain_phase=total, phase_check=check)
    return total


def calculate(root):
    original = json.loads(score.PATH.read_bytes())
    score.check(original)
    runs = {}
    for base, key, data in collect.cases(root):
        if len(key.split("-")) > 2:
            continue
        record = original["runs"][key]
        info, tape, signs, seal = collect.source(base, key, data)
        if seal != record["seal"]:
            raise ValueError("seal")
        lab = tape["lab"]
        kept, _, _ = collect.rows(info, lab, False)
        rows = [r for r in kept if r["cut"][1] == r["cut"][0] + 1]
        old = [r for r in record["rows"] if r[8] == 2]
        words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
        gains = [integral(r, words, lab) for r in rows]
        est = forecast.calculate(info, tape, rows)
        terms = []
        for r, k, o, (p, d, _, _) in zip(rows, gains, old, est, strict=True):
            if (
                r["origin"],
                r["t"],
                r["j"],
                read.backwards(info, lab, signs, r),
                *forecast.interval(r),
            ) != (o[0], o[3], o[4], o[5], o[6], o[7]):
                raise ValueError("different hand")
            if max(d, abs(p["native"] - o[9])) > forecast.PAD:
                raise ValueError("reader disagreement")
            terms.append(
                [o[0], k, round(p["gain_only"], 12), round(p["force_only"], 12), d]
            )
        runs[key] = terms
        print(key, len(terms), file=sys.stderr, flush=True)
    return dict(
        receipts_sha256=collect.archive.digest(score.PATH),
        plan_sha256=collect.archive.digest(PLAN),
        runs=runs,
    )


def summarize(rows):
    return dict(
        n=len(rows),
        against_gain_only=score.logs(rows, 10)["lower"],
        against_force_only=score.logs(rows, 12)["lower"],
    )


def report():
    data = json.loads(FILE.read_bytes())
    if data["receipts_sha256"] != collect.archive.digest(score.PATH) or data[
        "plan_sha256"
    ] != collect.archive.digest(PLAN):
        raise ValueError("custody")
    orig = json.loads(score.PATH.read_bytes())
    keys = set(score.check(orig)["by"])
    if set(data["runs"]) != keys:
        raise ValueError("different starts")
    rows = []
    by = {}
    nonzero = 0
    for key, items in data["runs"].items():
        selected = [r for r in orig["runs"][key]["rows"] if r[8] == 2]
        for r, (i, k, g, f, d) in zip(selected, items, strict=True):
            if i != r[0] or not 0 <= d <= forecast.PAD:
                raise ValueError("wrong prediction")
            if k == 0 and max(abs(g - r[10]), abs(f - r[9])) > 1e-10:
                raise ValueError("zero gain")
            nonzero += int(k != 0)
            r[10], r[12], r[13] = g, f, d
        by[key] = summarize(selected)
        rows.extend(selected)
    return dict(
        sha256=collect.archive.digest(FILE),
        nominal=log(200),
        nonzero=nonzero,
        max_error=max(r[13] for r in rows),
        all=summarize(rows),
        no_like=summarize([r for r in rows if not r[2]]),
        by=by,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(calculate(Path(sys.argv[1])), separators=(",", ":")))
    else:
        print(json.dumps(report(), indent=1))
