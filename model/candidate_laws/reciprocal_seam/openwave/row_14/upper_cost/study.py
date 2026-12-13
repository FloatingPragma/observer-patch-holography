"""One bridge, two directions and a retained record of the local work."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import erfc, exp, pi, sqrt
from pathlib import Path
import sys
import json
import networkx as nx
import numpy as np
from ...check_readings import check
from ..recoil_account import study as old

HERE = Path(__file__).resolve().parent
A, B = 16, 12
EDGE = (B, A)
STEP = F(1, 18)
SIGMA = F(1, 72)
MISS = F(1, 20)
EPS = F(616, 1000000)
ROUNDING = 1e-8
rnd = old.rnd
src = old.src


def overlap(gap):
    return exp(-(float(gap / SIGMA) ** 2) / 8)


def detector(shift):
    # Normal pointer with variance sigma^2 and a discrete nearest-bin control.
    y = round(shift / STEP)
    visibility = overlap(2 * shift)
    return dict(
        shift=str(shift),
        bin=y,
        sharp_plus=(1 + int(y == 0)) / 2,
        gaussian_plus=rnd((1 + visibility) / 2),
    )


def arms(t, stock, charged):
    # Common initial placement at 16. Each execution is entirely reversed.
    assert stock[B] == 0
    assert (stock[A] in (1, 2, 3)) if charged else (stock[A] == 4)
    spectra = []
    for bit in [0, 1]:
        pre = [EDGE] if bit else []
        x, f = old.base.book(t, stock, pre)
        # Both arms exchange the stock. Only this interval is metered.
        y, v = old.base.book(t, x, [EDGE])
        final, h = old.base.book(t, y, [EDGE] if not bit else [])
        assert final == stock and not any(f + v + h)
        assert x[A] == y[B] and x[B] == y[A]
        e = t.seams.index(EDGE)
        assert v[e] == src.Q[y[B]] - src.Q[x[B]] and f[e] == src.Q[x[B]]
        assert sum(abs(v)) == int(charged)
        # Both paths have one mismatch, and the local transposition has zero diagonal expectation.
        assert {x[A], x[B]} == {y[A], y[B]} and x[A] != x[B]
        bill = F(int((2 * f[e] + v[e]) * v[e]), 18)
        assert bill == (1 - 2 * bit) * int(charged) * STEP
        spectra.append([x[B], y[B], int(v[e]), str(bill)])
        # One copy, one control. Ignore the reverse stroke in the meter.
        z = stock
        current = np.zeros_like(f)
        work = F(0)
        for _ in range(5):
            for word, on in [
                (pre, False),
                ([EDGE], True),
                ([EDGE] if not bit else [], False),
            ]:
                z, delta = old.base.book(t, z, word)
                if on:
                    work += F(int((2 * current[e] + delta[e]) * delta[e]), 18)
                current += delta
            assert z == stock and not current.any()
        assert work == 5 * bill
    return spectra


def histories(t, g, f, r, w):
    assert sorted(g[B]) == [A] and sorted(g[A]) == [0, B]
    assert (not any(f.c[t.seams.index(EDGE)])) and max(g.degree[i] for i in g) == 3
    assert g.degree[r[3]] == 3
    assert not (set(g[0]) & set(r + [w]))
    charges = set()
    calm = set()
    colours = src.colour_arms()[0]
    tips = [r[i] for i in (1, 2, 4, 5, 7, 8)]
    borrow = min(nx.all_shortest_paths(g, tips[0], A))
    move = list(zip(borrow, borrow[1:]))
    move += move[:-1][::-1]
    assert B not in borrow
    cnt = 0
    stocks = old.source(g, r, w)
    for x, z in product(stocks.values(), colours):
        s = x.copy()
        for i, c in zip(tips, z, strict=True):
            s[i] = c
        for active in (False, True):
            init = s.copy()
            init[0] = 4
            seq = move if active else [(0, A)]
            y, j = old.base.book(t, init, seq)
            assert y[B] == 0 and y[A] == (z[0] if active else 4)
            values = arms(t, y, active)
            (charges if active else calm).add(tuple(map(tuple, values)))
            back, v = old.base.book(t, y, seq[::-1])
            assert back == init and not any(j + v)
            cnt += 2
    assert len(calm) == 1 and len(charges) == 3
    return dict(
        checks=cnt,
        borrow=borrow,
        upper=list(map(list, calm.pop())),
        colours=[list(map(list, a)) for a in sorted(charges)],
    )


def run(mounted=False):
    raw = (old.HERE / "result.json").read_bytes()
    head = json.loads(raw)
    t, m, D, f, d = old.base.chart(mounted)
    assert (
        d == head["archive_sha256"]
        and head["manifest_sha256"] == old.base.prev.old.source.PINS[0]
    )
    case = head["layouts"][1]
    r, w = old.CASES[1]
    assert case["holders"] == r and case["station"] == w
    assert case["extra_upper"]["site"] == 0
    gaps = [F(y["gap"]) for y in case["records"]]
    threshold = min(gaps) - EPS - F(1, 6)
    needed = 1
    while STEP / (2 * needed) >= threshold:
        needed += 1
    assert needed == 5 and F(6084, 1000000) < threshold
    upper = STEP / (2 * needed)
    # Compare records with no calibration of a hidden zero.
    ceiling = 2 * sqrt(float(MISS * (1 - MISS)))
    assert erfc(float(STEP / SIGMA) / (2 * sqrt(2))) < MISS
    models = []
    for u, lower in [(F(0), F(0)), (F(17, 2500), -F(1, 6)), (F(1, 6), -F(1, 6))]:
        rows = []
        for strokes in (1, 4, 5):
            rows.append(dict(strokes=strokes, **detector(strokes * u)))
        models.append(
            dict(
                upper=str(u),
                lower=str(lower),
                first_order=[rnd(g + lower - u) for g in gaps],
                responses=rows,
            )
        )
    assert (
        models[1]["first_order"][1] < 0 and models[1]["responses"][1]["sharp_plus"] == 1
    )
    assert max(models[2]["first_order"]) < 0
    # Work deposited by a portable upper relative to a vacancy.
    charge_bound = F(1, 6)
    assert models[1]["responses"][-1]["sharp_plus"] == 0.5
    assert all(g - charge_bound - upper - EPS > 0 for g in gaps)
    # Failing upper/vacancy current and a label-sensitive return.
    theta = pi / 6
    return dict(
        **{
            k: head[k] for k in ("release", "manifest_sha256", "archive_sha256", "seed")
        },
        prior_sha256=sha256(raw).hexdigest(),
        assay=histories(t, m.graph, f, r, w),
        bridge=list(EDGE),
        quantum=str(STEP),
        sigma=str(SIGMA),
        field=dict(
            neutral=1,
            calibration=rnd((1 + overlap(STEP)) / 2),
            opposite=rnd((1 + overlap(2 * STEP)) / 2),
            marked=0.5,
            miss=rnd(erfc(float(STEP / SIGMA) / (2 * sqrt(2)))),
            phase_plus=rnd((1 + np.cos(theta)) / 2),
            gaussian_threshold=rnd((1 + overlap(2 * threshold)) / 2),
        ),
        requirement=dict(
            needed=needed,
            threshold=rnd(threshold),
            estimate=rnd(upper),
            epsilon=float(EPS),
            miss=float(MISS),
            max_visibility=rnd(ceiling),
            max_plus=rnd((1 + ceiling) / 2),
            guarantee=[rnd(g - F(1, 6) - EPS - upper) for g in gaps],
        ),
        alternatives=models,
    )


if __name__ == "__main__":
    r = run("--mounted" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(file.read_bytes()), {}, floats=ROUNDING)
    print(r)
