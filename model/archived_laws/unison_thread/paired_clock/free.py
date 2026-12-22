"""Paired comparisons on the unconditioned tail of complete settlements."""

import json
from pathlib import Path
import sys
import numpy as np
from . import receipt, settle as s, blank


def read(level, arm, raw, off):
    key = f"L{level}-{arm}"
    empty = arm == "blank"
    options = dict(settings=blank.BOOK, pin=blank.pin) if empty else {}
    info, tape = receipt.delivery(key, off if empty else raw, **options)
    _, gain, words = receipt.observe(
        key, info, tape, settings=blank.BOOK if empty else s.BOOK
    )
    return tape, gain, words, info["ballots"]


def row(k, home, edge, run):
    tape, _, words, ranks = run
    opening = words[k, :, 0] // 27
    n = int(opening[home])
    visits = tape["lab"][k, home]
    data = []
    for v, code in zip(visits, words[k, home], strict=True):
        j = int(v)
        e = edge[home, j]
        orient = 1 if home < j else -1
        c = float(tape["close"][k - 1, e] * orient)
        delta = int(n - opening[j])
        priority = delta * c - abs(delta) / 2
        win = bool((tape["lo"][k, e] - tape["hi"][k, e]) * orient > 0)
        data.append(
            dict(
                partner=j,
                open=int(opening[j]),
                close=c,
                score=priority,
                win=win,
                word=int(code),
            )
        )
    if data != sorted(data, key=lambda x: (-x["score"], -ranks[x["partner"]])):
        raise ValueError("appointment")
    isolate = n != 1 and all(x["open"] == x["word"] // 9 % 3 == 1 for x in data)
    first = next(
        (x["partner"] for x in data if x["word"] // 27 != x["word"] // 3 % 3), None
    )
    if isolate and first != next(
        (x["partner"] for x in data if x["win"] == (n == 0)), None
    ):
        raise ValueError("wrong departure")
    return dict(
        home=int(home),
        load=n,
        single_partners=isolate,
        first_transfer=first,
        visits=data,
    )


def compare(pairs, x, y):
    a, ga, wa, _ = x
    b, gb, wb, _ = y
    n = min(len(ga), len(gb))
    step = ga[0] - gb[0]
    addr = {tuple(p): i for i, p in enumerate(pairs)}
    edge = addr | {p[::-1]: i for p, i in addr.items()}
    result = []
    opened = False
    changed = False
    for t in range(s.END, n):
        homes = np.flatnonzero(np.any(a["lab"][t] != b["lab"][t], axis=1))
        diff = np.flatnonzero(ga[t] != gb[t])
        order = np.flatnonzero((a["lo"][t] > a["hi"][t]) != (b["lo"][t] > b["hi"][t]))
        if len(order):
            raise ValueError("mismatched fresh offer winners")
        d = dict(write=t + 1, changed_appointments=len(homes), changed_gains=len(diff))
        if not changed:
            np.testing.assert_array_equal(wa[t, :, 0] // 27, wb[t, :, 0] // 27)
            np.testing.assert_allclose(
                a["close"][t - 1] - b["close"][t - 1], step, atol=1e-7, rtol=0
            )
            loads = wa[t, :, 0] // 27
            eligible = np.flatnonzero(
                (step != 0) & (loads[pairs[:, 0]] != loads[pairs[:, 1]])
            )
            if not np.all(np.isin(homes, pairs[eligible].ravel())):
                raise ValueError("unexpected remote reorder")
            d["unequal_on_changed_cut"] = pairs[eligible].tolist()
            if len(homes) and not opened or len(diff):
                d["encounters"] = [[row(t, h, edge, v) for v in (x, y)] for h in homes]
            if len(diff):
                if not len(homes):
                    raise ValueError("transfer without changed setting")
                d["first_changes"] = [
                    [int(i), int(j), int(ga[t, e]), int(gb[t, e])]
                    for e in diff
                    for i, j in [pairs[e]]
                ]
            opened = opened or len(homes) > 0
            changed = len(diff) > 0
        result.append(d)
    return result


def provenance(raw, off):
    if s.digest(raw / "manifest.json") != s.digest(
        blank.forecast.VIEW / "manifest.json"
    ):
        raise ValueError("changed run")
    if (
        json.loads((off / "manifest.json").read_bytes())
        != json.loads((s.HERE / "blank.json").read_bytes())["manifest"]
    ):
        raise ValueError("changed control")


def report(raw, off):
    provenance(raw, off)
    data = {}
    for level in (2, 3):
        runs = {a: read(level, a, raw, off) for a in ("pp", "pm", "blank")}
        pairs = s.layout(level)[0]
        for a, b in (("pp", "blank"), ("pm", "blank"), ("pp", "pm")):
            data[f"L{level}-{a}-{b}"] = compare(pairs, runs[a], runs[b])
    return data


if __name__ == "__main__":
    print(json.dumps(report(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
