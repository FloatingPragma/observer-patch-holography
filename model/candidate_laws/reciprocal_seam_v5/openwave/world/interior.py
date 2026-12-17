"""Predict a strict primary contact and its signed contrast from earlier loads."""

import json
from collections import Counter, defaultdict
from math import prod
from pathlib import Path

import numpy as np

from ... import dynamics as law
from . import frames, stress

OUT = Path(__file__).with_suffix(".json")


def panel():
    names, edges, rows = stress.panel()
    survey = json.loads((OUT.parents[1] / "echo" / "survey.json").read_bytes())
    assert survey["manifest"] == frames.stream.PIN and survey["sites"] == names
    d = survey["distance"][names.index(1115)]
    cuts = [i for i, (a, b) in enumerate(edges) if (d[a] <= 3) != (d[b] <= 3)]
    assert cuts == [5, 6, 9] and all(d[h] <= 3 for k in (10, 15) for h in edges[k])
    assert [[names[i] for i in edges[k]] for k in (8, 9, 10, 15)] == [
        [1106, 1118],
        [1106, 1107],
        [1118, 1119],
        [1114, 1117],
    ]
    endpoints = sorted({i for k in cuts for i in edges[k]})
    incident = [k for k, e in enumerate(edges) if set(e).intersection(endpoints)]
    labels = list(zip(law.LOADS, law.Q, strict=True))
    first = {}
    for r in rows:
        for h, m, q in zip(r["owners"], r["incoming"], r["charges_in"], strict=True):
            first.setdefault(h - stress.BASE, labels.index((m, q)))
    return [first[n] for n in names], edges, cuts, endpoints, incident


def check(records):
    """Check the conditional probabilities separately at every team record."""
    summary = Counter()
    for group in records.values():
        (i,) = {k[0] for k in group}

        def total(e2=None, e10=None, birth=None, group=group):
            return sum(
                w
                for (_, x, y, b), w in group.items()
                if e2 in (None, x) and e10 in (None, y) and birth in (None, b)
            )

        mass = total()
        assert total(e2=0) == total(e2=1) and total(e2=1, birth=True) == 0
        assert 8 * total(birth=True) == (3 - i) * mass
        if not i:
            assert total(e10=0) == total(e10=4)
            assert 4 * total(e10=0, birth=True) == total(e10=0)
            assert 2 * total(e10=4, birth=True) == total(e10=4)
        summary[i] += mass
    return {"records": len(records), "masses": [summary[0], summary[1]]}


def contact(branches):
    """Only branches with identical exterior, earlier electric links and tape interfere."""
    edge = (stress.BASE + 1114, stress.BASE + 1117)
    s = law.Sector([edge], {edge[0]: 4, edge[1]: 5}, [0])
    assert s.words == ((4, 5), (5, 4)) and s.fluxes == ((0,), (-3,))
    rays = np.stack(list(branches.values()))
    assert np.all(rays[:, 0] != 0) and np.array_equal(rays[:, 0], -rays[:, 1])
    mass = float(np.linalg.norm(rays) ** 2)
    intact = 0.0
    for v in rays:
        weight = float(np.vdot(v, v).real)
        intact += weight * abs(s.evolve(1, v / np.sqrt(weight))[1]) ** 2
    copied = sum(abs(s.evolve(1, v)[1]) ** 2 for v in np.eye(2)) / 2
    return {
        "branches": len(branches),
        "strict_mass": mass,
        "first_after_strict": float(intact / mass),
        "first_after_copy": float(copied),
    }


def report():
    stocks, edges, cuts, rim, incident = panel()
    records = [defaultdict(Counter), defaultdict(Counter)]
    rays = defaultdict(lambda: np.zeros(2, dtype=complex))
    early = Counter()
    short = set()
    counts = Counter()
    for (x, f, t), v in law.primary(stocks, edges, [0] * 16).items():
        denom = prod(1 << abs(m - n) for _, _, m, n, _ in t)
        assert 16384 % denom == 0 and abs(abs(v) ** 2 * denom - 1) < 1e-12
        w = 16384 // denom
        assert all(abs(m - n) < 2 for _, _, m, n, _ in t[:-1])
        left, right = t[8][2:4]
        after = t[9][2]
        i = int(left == 1) + int(right == 1) - int(after == 1)
        B = sum(t[k][2:4].count(1) for k in cuts)
        assert i == int(t[10][2:4] == (1, 1)) and B - int(right == 1) == 3 - i
        assert f[4] != 3 or right == 2
        short.add((left, right, after))
        if (left, right) == (1, 2):
            assert f[5] == f[8] == 0
            early[i] += w
        birth = t[15][2:4] == (0, 2)
        assert birth == (f[2] == f[12] == 0)
        view = (tuple((t[k][2:4], f[k]) for k in incident), tuple(x[k] for k in rim))
        records[0][view][i, f[2], f[10], birth] += w
        if f[4] == 3:
            records[1][view][i, f[2], f[10], birth] += w
        counts[i, birth] += w
        if birth:
            a, b = edges[15]
            arm = (((4, 5), 0), ((5, 4), -3)).index(((x[a], x[b]), f[15]))
            outside = tuple(value for k, value in enumerate(x) if k not in (a, b))
            rays[outside, f[:15], t][arm] += v
    return {
        "manifest": frames.stream.PIN,
        "all": check(records[0]),
        "guard": check(records[1]),
        "early_ambiguous": [early[0], early[1]],
        "three_load_words": len(short),
        "births": [counts[0, True], counts[1, True]],
        "release": contact(rays),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
