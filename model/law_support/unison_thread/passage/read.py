"""Flight-only clock alternatives and a hidden remote setting on ordinary releases."""

from collections import Counter
from decimal import Decimal, localcontext
import json
from math import log, fsum

import numpy as np

from ...chime import memory, sphere
from ...unison_spindle.law import BASIS, FREQUENCIES, STEP
from .. import confirm
from ..natural_return.read import follow
from ..turnaround import forecast
from . import settle

PAD = 1e-7
ALTS = ("hidden", "stopped", "half")


def select(info, lab):
    addresses = [
        dict(zip(ns, map(int, labels), strict=True))
        for ns, labels in zip(info["neighbors"], memory.chart(info)[2], strict=True)
    ]
    codes = sphere._codes(info).reshape(len(lab[0]), len(lab), 3)
    tracks = []
    for home, load in enumerate(info["initial_loads"]):
        if load != 1:
            item = follow(home, load - 1, codes, lab, addresses)
            if item:
                tracks.append(item)
    if len(tracks) != 2 * info["strict_repairs"]:
        raise ValueError("unmatched loss")
    uses = Counter((t, e) for row in tracks for t, e, *_ in row["events"])
    chosen = []
    for row in tracks:
        local = set(info["neighbors"][row["j"]]) | {row["j"]}
        moves = []
        markers = []
        for t, e, i, j, _, _, word, _ in row["events"]:
            a, b, x = (word // p % 3 for p in (27, 9, 3))
            if abs(a - b) == 2:
                break
            if b == 1 and a != x:
                moves.append(t)
            if (
                1 < t < row["t"]
                and not local.intersection([i, j])
                and b == 1
                and a != 1
                and uses[t, e] == 1
            ):
                markers.append((t, e))
        if markers:
            chosen.append(
                dict(
                    **row,
                    movement=sorted(set(moves)),
                    markers=markers,
                    hops=len(moves),
                    dwell=[],
                    launch=[],
                    reply=[list(z) for z in markers],
                )
            )
    if not chosen or len({m for r in chosen for m in r["markers"]}) != sum(
        len(r["markers"]) for r in chosen
    ):
        raise ValueError("no distinct channel")
    return chosen


def predictions(info, tape, rows):
    seqs = forecast.transforms(info, tape, rows)
    half = (
        BASIS * np.exp(-1j * (np.pi / 6) * (np.sqrt(3) / 2) * FREQUENCIES)
    ) @ BASIS.conj().T
    result = []
    for row, seq in zip(rows, seqs, strict=True):
        vector = np.tile(forecast.field.RESET[:, None], (1, 3))
        rho = forecast.project(vector[:, 0])
        t = hits = 0
        for kind, mat, param in seq:
            if kind == "free":
                t += 1
            if kind == "free" and t in row["movement"]:
                vector[:, 0] = STEP @ vector[:, 0]
                vector[:, 2] = half @ vector[:, 2]
            else:
                vector = mat @ vector
            if kind == "reply":
                hits += 1
                rho = forecast.average(rho, *param, 1)
            else:
                rho = mat @ rho @ mat.conj().T
        if hits != len(row["markers"]) or t != row["t"]:
            raise ValueError("missing exposure")
        v = (
            forecast.EYE[:, 0] + (1j if row["j"] % 2 else 1.0) * forecast.EYE[:, 3]
        ) / np.sqrt(2)
        p, stop, slow = abs(v.conj() @ vector) ** 2
        result.append(
            dict(
                p=float(p),
                hidden=float((v.conj() @ rho @ v).real),
                stopped=float(stop),
                half=float(slow),
            )
        )
    return result


def extract(info, tape, hands):
    from . import audit

    rows = select(info, tape["lab"])
    left = predictions(info, tape, rows)
    right = audit.forecast(info, tape, rows)
    reports = []
    for row, x, y in zip(rows, left, right, strict=True):
        error = max(abs(v - y[k]) for k, v in x.items())
        if not error <= PAD or any(not 0 <= v <= 1 for v in x.values()):
            raise ArithmeticError("not certified")
        s = int(hands[row["t"] - 1, row["j"]])
        if abs(s) != 1:
            raise ValueError("missing sign")
        chance = {k: v if s == 1 else 1 - v for k, v in x.items()}
        scores = {k: log((chance["p"] - PAD) / (chance[k] + PAD)) for k in ALTS}
        reports.append(
            dict(
                **{
                    k: row[k]
                    for k in (
                        "origin",
                        "t",
                        "j",
                        "ambiguous",
                        "markers",
                        "movement",
                        "hops",
                    )
                },
                **x,
                error=error,
                sign=s,
                logs=scores,
            )
        )
    return reports


def summary(rows):
    if not rows:
        return dict(n=0)
    n = sum(r["sign"] == 1 for r in rows)
    with localcontext() as ctx:
        ctx.prec = 50
        c = confirm.count_test([Decimal.from_float(r["p"]) for r in rows], n)
    # The planned cutoff here is .005 rather than the original .01.
    return dict(
        n=len(rows),
        plus=n,
        expected=fsum(r["p"] for r in rows),
        tails=[c["low"], c["high"]],
        discrepancy=c["high"] < 0.005,
        markers=sum(len(r["markers"]) for r in rows),
        max_error=max(r["error"] for r in rows),
        logs={k: fsum(r["logs"][k] for r in rows) for k in ALTS},
    )


def report(root=settle.ROOT):
    data = {key: extract(*settle.read(key, root)) for key in settle.cases(root)}
    panels = {}
    for level in ("L3", "L2"):
        rows = [r for k, group in data.items() if k.startswith(level) for r in group]
        main = summary(rows)
        panels[level] = dict(
            primary=main,
            above={k: z > log(600) for k, z in main["logs"].items()},
            unambiguous=summary([r for r in rows if not r["ambiguous"]]),
        )
    return dict(
        manifest=settle.digest(root / "manifest.json"),
        view=settle.digest(root / "hashes.json"),
        panels=panels,
        starts={key: summary(rows) for key, rows in data.items()},
        reports=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
