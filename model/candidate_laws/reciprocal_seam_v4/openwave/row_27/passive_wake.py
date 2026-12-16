"""A charge pulse reaches an untouched pair. A control reverses the field work."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import integer_wake as iw
from ..row_26 import free_return as fr

OUT = Path(__file__).with_suffix(".json")
LAUNCH = [
    (7736, 7784, -7),
    (7764, 7767, -4),
    (7737, 7739, 1),
    (7412, 7456, -8),
    (7732, 7735, 1),
    (7781, 7783, 6),
    (7432, 7435, -5),
    (7765, 7773, 5),
    (7408, 7411, 2),
    (7768, 7780, -1),
    (7425, 7427, 5),
    (6960, 7728, 7),
    (7745, 7756, -2),
    (7748, 7780, 10),
    (7425, 7436, 4),
]
CONTROL = [
    (7412, 7415, 6),
    (7413, 7415, -12),
    (4400, 4403, -4),
    (6960, 7728, 17),
    (7413, 7421, 12),
    (6993, 6995, -3),
    (7001, 7003, -1),
    (6965, 6967, -2),
    (7017, 7019, -2),
    (6992, 6995, -2),
    (7424, 7427, 2),
    (7425, 7436, 4),
    (7428, 7560, -7),
    (7760, 7808, 2),
    (4400, 4592, -12),
    (4401, 4403, 19),
    (4404, 7416, 2),
]
TYPES = tuple(5 if k in "GDE" else 0 if k == "K" else 1 for k in fr.pw.ORDER)
PAIRS = ("GA", "CD", "EH")
VISITS = 12800


def prepare(control):
    p, dist, _ = iw.setup()
    g = p.chart
    h = p.faces["homes"]
    pairs = [(h[a], h[b]) for a, b in PAIRS]
    bk = h["B"], h["K"]
    for edge in pairs + [bk]:
        for a in edge:
            assert all(dist[g.index[a, b]] <= 1 for b in g.rows[a] if b > 0)
    turns = []
    for i, j, n in LAUNCH + (CONTROL if control else []):
        a, b = iw.wave.link(i, j)
        assert (a, b) in g.index
        turns.append((a, b, n))
    e = fr.outside.launch(p, TYPES, turns)
    labels = {h[k]: t for k, t in zip(fr.pw.ORDER, TYPES, strict=True)}
    x, y = iw.wave.link(7765, 7786)
    assert x in g.rows[h["G"]] and y in g.rows[x]
    fr.outside.add(e, (x, y), -1)
    labels[x] = labels[y] = 1
    fr.check_charges(e, labels)
    return p, labels, e, pairs, bk


def trial(control, active):
    p, labels, e, pairs, bk = prepare(control)
    g = p.chart
    z = [F()] * len(g.area)
    ports = [(a, b) for a in bk for b in g.rows[a] if b > 0]

    def listen():
        return tuple((e[t], z[g.index[t]]) for t in ports)

    def fields():
        return list(map(str, [e[t] for t in pairs]))

    endpoints = [fields()]
    stock = labels.copy()
    if active:
        jumps = [fr.release(p, edge, e, labels) for edge in pairs]
        assert jumps == [4, -4, 4]
        fr.check_charges(e, labels)
    history = [listen()]
    response = [str(e[bk])]
    for _ in range(3):
        last = e
        e, z = fr.balance.step(g, (e, z))
        history.append(listen())
        response.append(str(e[bk]))
    endpoints.append(fields())
    work = F()
    if active:
        work = (
            sum(j * (e[t] - last[t]) for t, j in zip(pairs, jumps, strict=True)) / 108
        )
        back = [fr.release(p, edge, e, labels) for edge in pairs]
        assert back == [-4, 4, -4]
    assert labels == stock
    fr.check_charges(e, labels)
    assert listen() == history[-1]
    endpoints.append(fields())
    short = iw.meter(p, bk, labels, e)
    detector = fr.pw.Sector([bk], {k: labels[k] for k in bk}, [int(e[bk])])
    turn = np.column_stack([detector.evolve(1, v) for v in np.eye(2)])
    moved = np.linalg.matrix_power(turn, VISITS)[detector.swaps[0, 0], 0]
    return history, dict(
        BK=response,
        GA_CD_EH=endpoints,
        work=str(work),
        hop_odd_two=short,
        K_late=float(abs(moved) ** 2),
    )


def report():
    p, _, _, pairs, bk = prepare(False)
    result = {}
    for name, active in (("active", True), ("parked", False)):
        hist, base = trial(False, active)
        check, alt = trial(True, active)
        assert hist == check
        result[name] = [base, alt]
    parts = [
        next(iw.wake(p.chart, [(t, j)], 3, 0))[bk]
        for t, j in zip(pairs, (4, -4, 4), strict=True)
    ]
    return dict(
        chart=p.reg["chart_sha256"],
        types=TYPES,
        parts=list(map(str, parts)),
        late_visits=VISITS,
        **result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
