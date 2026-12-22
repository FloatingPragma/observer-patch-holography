"""Padded likelihoods and a two-sided count diagnostic on disjoint releases."""

import json
from math import ceil, floor, fsum, log
import numpy as np

from . import collect, forecast

PAD = forecast.PAD + 1e-12
PATH = collect.HERE / "receipts.json"


def eligible(row):
    return row[13] <= forecast.PAD


def logs(rows, col):
    scores = []
    for row in rows:
        if col == 11 and row[6] == row[7]:
            continue
        p, q = row[9], row[col]
        if row[5] == -1:
            p, q = 1 - p, 1 - q
        if min(p, q) < 0 or max(p, q) > 1:
            raise ValueError("invalid detector")
        if p <= PAD:
            return dict(n=len(rows), lower=None)
        scores.append(log((p - PAD) / (q + PAD)))
    return dict(n=len(scores), lower=floor(fsum(scores) * 1e6) / 1e6)


def summary(rows):
    n = len(rows)
    if not n:
        return dict(n=0)
    keep = [r for r in rows if eligible(r)]
    if not keep:
        return dict(n=n, retained=0)
    dist = np.ones(1)
    observed = 0
    for r in keep:
        p = r[9]
        observed += int(r[5] == 1)
        dist = np.convolve(dist, [1 - p, p])
    tail = 2 * min(dist[: observed + 1].sum(), dist[observed:].sum())
    return dict(
        n=n,
        retained=len(keep),
        max_error=max(r[13] for r in rows),
        plus=observed,
        expected=round(fsum(r[9] for r in keep), 6),
        count_tail_high=min(
            1.0, ceil((float(tail) + 2 * len(keep) * PAD + 1e-11) * 1e8) / 1e8
        ),
        scores={k: logs(keep, i + 9) for i, k in enumerate(forecast.NAMES) if i},
    )


def groups(rows):
    return {
        name: summary([r for r in rows if (r[8] == 2) == small])
        for name, small in (("back", True), ("around", False))
    }


def check(receipts):
    if receipts["plan"] != collect.archive.digest(collect.HERE / "PLAN.md") or receipts[
        "manifests"
    ] != {k: collect.archive.digest(v) for k, v in collect.ROOTS.items()}:
        raise ValueError("different inputs")
    raw = receipts["runs"]
    keys = {
        k
        for name, p in collect.ROOTS.items()
        for k in json.loads(p.read_bytes())["cases"]
        if name != "thread-compass-157" or k.startswith("L3-")
    }
    if set(raw) != keys:
        raise ValueError("different starts")
    all_rows = []
    by = {}
    for k, item in raw.items():
        lines = item["rows"]
        if len(k.split("-")) > 2:
            if lines:
                raise ValueError("repeated signs")
            continue
        if not lines or len({(r[3], r[4]) for r in lines}) != len(lines):
            raise ValueError("missing or duplicate detector")
        if any(
            abs(r[5]) != 1
            or not (1 <= r[6] <= r[7] <= r[3] <= collect.END)
            or not all(0 <= p <= 1 for p in r[9:13])
            or not (r[13] >= 0)
            or r[8] < 2
            or len(r[-1]) != r[8]
            or len(set(r[-1])) != r[8]
            for r in lines
        ):
            raise ValueError("wrong witness")
        by[k] = groups(lines)
        all_rows.extend(lines)
    return dict(
        nominal=log(600),
        all=groups(all_rows),
        no_like=groups([r for r in all_rows if not r[2]]),
        equal_write=groups([r for r in all_rows if r[6] == r[7]]),
        by=by,
    )


def report():
    data = json.loads(PATH.read_bytes())
    return dict(sha256=collect.archive.digest(PATH), **check(data))


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
