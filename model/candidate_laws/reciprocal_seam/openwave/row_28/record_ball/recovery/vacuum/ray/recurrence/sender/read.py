"""Date an autonomous pulse by a passive measurement at its sending owner."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import read as recurrence
from ...transfer.ground import read as ground

HERE = Path(__file__).resolve().parent
ray = recurrence.ray
SCALE = 10**14
PAIR = (0, 43)


def sharp(m):
    cat = json.loads(ray.marker.CAT.read_bytes())
    sources = json.loads(ray.MODES.read_bytes())["sharp"]["strict_seams"]
    menu = ray.preparations.witness(m["seed"], sources)
    words = {j: tuple(map(int, w)) for w, j in menu.items()}
    assert len(words) == 64 and [s["edge"] for s in sources] == ground.SOURCES
    assert len(cat["all_matched_openings"]) == 32
    assert set(words) == {x for pair in cat["all_matched_openings"] for x in pair}
    for a, b in cat["all_matched_openings"]:
        x, y = words[a], words[b]
        assert x[2] == -3 and y[2] == 0 and x[:2] + x[3:] == y[:2] + y[3:]
    assert list(PAIR) in cat["all_matched_openings"]
    assert words[0] == (0, 3, -3, -3, -3, 0)
    starts = {i: dict(zip(ground.SOURCES, w, strict=True)) for i, w in words.items()}
    f, g = [ray.column(m, cat["source"], starts[i])[1] for i in PAIR]
    assert [f[t][70] for t in (2, 3)] == [-Q(13, 9), -Q(137, 81)]
    assert [g[t][70] for t in (2, 3)] == [-Q(19, 27), -Q(7, 9)]
    return words, [[f[t][j] - g[t][j] for t in (2, 3)] for j in (70, 71)]


def trajectory(m):
    # Integer direct field evolution. e=9^t E and q=9^t B/3.
    rows, _ = recurrence.aperture(m)
    e = [0] * len(rows)
    e[71] = -3
    q = [0] * 27
    for _ in range(m["ticks"] + 1):
        yield e[70], e[71], e[72]
        q = [9 * x for x in q]
        for x, row in zip(e, rows, strict=True):
            for f, s in row:
                q[f] -= s * x
        for i, row in enumerate(rows):
            e[i] = 9 * e[i] + sum(s * q[f] for f, s in row)


def gaps(m, targets, words):
    # Also retain the nearest different answer with no matched subtraction on 70.
    raw = [None, None]
    margins = [[None, None], [None, None]]
    inputs = [max((w[i] for w in words.values()), key=abs) for i in range(6)]
    ids = {sum((1 << i) for i, v in enumerate(w) if v): j for j, w in words.items()}
    assert len(ids) == 64
    assert all(
        x in (0, y) for w in words.values() for x, y in zip(w, inputs, strict=True)
    )
    unit = 1
    first_four = []
    for age, (v, cols) in enumerate(
        zip(trajectory(m), recurrence.columns(m, ground.SOURCES), strict=True)
    ):
        assert sum(v) == -3 * unit and abs(v[1]) <= 3 * unit
        if age < 4:
            first_four.append(v[1])
        assert v[0] == -3 * cols[70][2]
        readings = [0]
        for x, y in zip(inputs, cols[70], strict=True):
            step = x * y
            readings += [a + step for a in readings]
        for c, series in enumerate(targets):
            for i, f in enumerate(series):
                x = -f.numerator * unit
                y = f.denominator
                d = abs(abs(v[c]) * y - x)
                assert (d == 0) == (age == 2 + i)
                if age == 2 + i:
                    assert v[c] * y == -x
                else:
                    gap = (d * SCALE // (unit * y), age)
                    if margins[c][i] is None or gap < margins[c][i]:
                        margins[c][i] = gap
                if c == 0:
                    ds = [abs(abs(z) * y - x) for z in readings]
                    best = min(a for a in ds if a)
                    alternative = (best * SCALE // (unit * y), age, ids[ds.index(best)])
                    if raw[i] is None or alternative < raw[i]:
                        raw[i] = alternative
        unit *= 9
    assert age == 3000
    assert margins[1][0][1] == 4 and margins[1][1][1] == 1178
    # If the later count is three, the first has only four candidates including ties.
    first = targets[1][0]
    early = [abs(Q(x, 9**i) - first) for i, x in enumerate(first_four) if i != 2]
    assert min(early) == Q(28, 81)
    assert min(early) * SCALE > margins[1][1][0] > Q(235, 1000) * SCALE
    return margins, raw


def measure(root=None):
    p = json.loads((recurrence.HERE / "record.json").read_bytes())
    chart = ray.marker.FIELD / "manifest.json"
    assert ray.marker.digest(chart) == p["chart_sha256"]
    m = json.loads(chart.read_bytes())
    if root:
        assert recurrence.read(root) == p
    words, targets = sharp(m)
    assert targets == [[-Q(20, 27), -Q(74, 81)], [-Q(41, 27), -Q(95, 81)]]
    margins, raw = gaps(m, targets, words)
    edges, _, C = ground.setup()
    assert [edges[i][0] for i in (70, 71, 72)] == [1597173417] * 3
    assert (np.abs(C).sum(axis=0) == 6).all() and np.abs(C).sum(axis=1).max() == 2
    lam, V = np.linalg.eigh(C.T @ C)
    assert min(lam) > 0 and max(lam) <= 12
    var = 9 * ((C @ V) ** 2 / np.sqrt(lam - lam * lam / 36)).sum(axis=1)
    lines = []
    for j in (70, 71):
        assert C[j] @ C[j] == 2
        assert 81 * 2 / (1 - Q(12, 36)) < 16**2
        lines.append(
            dict(
                edge=j,
                owners=list(edges[j]),
                ground_variance=round(float(var[j]), 9),
                tests=[
                    dict(
                        age=k + 2, shift=str(targets[j - 70][k]), gap_floor=v, closest=t
                    )
                    for k, (v, t) in enumerate(margins[j - 70])
                ],
            )
        )
    plans = []
    for copies, assays, err in [(40000, 2, Q(1, 10)), (170000, 3, Q(1, 20))]:
        effective = err if assays == 2 else 6 * err / (3 - err)
        assert 2 * effective * SCALE < margins[1][1][0]
        exponent = copies * err**2 / 64
        assert 2 * assays * exp(-float(exponent)) < 0.01
        plans.append(
            dict(
                per_arm_per_wait=copies,
                calibrate=assays == 3,
                error=str(err),
                effective=str(effective),
                tail_exponent=str(exponent),
            )
        )
    return dict(
        release=p["release"],
        run=p["run"],
        manifest_sha256=p["manifest_sha256"],
        recurrence_sha256=sha256(
            (recurrence.HERE / "record.json").read_bytes()
        ).hexdigest(),
        catalogue_sha256=ray.marker.digest(ray.marker.CAT),
        opening=list(PAIR),
        pairs=32,
        max_age=m["ticks"],
        scale=SCALE,
        source=lines,
        raw70_other=[dict(gap_floor=v, age=t, shot=j) for v, t, j in raw],
        ordered_gap_floor=margins[1][1][0],
        plans=plans,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(measure(parser.parse_args().mounted), indent=2))
