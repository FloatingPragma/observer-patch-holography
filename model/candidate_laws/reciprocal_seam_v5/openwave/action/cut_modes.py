"""Recover a full three-link quadratic form from local placement questions on the law."""

import json
from itertools import pairwise, permutations, product
from math import asin, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from ..echo import survey
from ..world import stress

OUT = Path(__file__).with_suffix(".json")
LINE = (1115, 1113, 1118, 1106)
SLOTS = [sorted(LINE).index(h) for h in LINE]
EDGES = list(pairwise(SLOTS))
# Four disjoint exterior branches. Held outside the release.
ARMS = ((1112, 1114), (790, 796, 785), (1119, 1117), (1107, 1104, 1105))
ROOT = (0, 0, 0, 3)
CHECK = (0, 3, 0, 0)
SIGNS = tuple(product((-1, 1), repeat=3))


def registration():
    names, _, rows = stress.panel()
    rank = {frozenset(n - stress.BASE for n in r["owners"]): r["depth"] for r in rows}
    depths = [rank[frozenset(e)] for e in pairwise(LINE)]
    assert depths == [3, 6, 15]
    # Unactivated arms carry a possible exterior supply. No larger release.
    branches = [
        [(1115, 1112), (1115, 1114)],
        [(1113, 790), (790, 796), (796, 785)],
        [(1118, 1119), (1119, 1117)],
        [(1106, 1107), (1107, 1104), (1107, 1105)],
    ]
    assert len(set(LINE).union(*ARMS)) == 14
    for arm, links in zip(ARMS, branches, strict=True):
        assert tuple(j for i, j in links) == arm
        assert all(frozenset(e) in rank for e in links)
    data = json.loads((survey.HERE / "survey.json").read_bytes())
    assert data["manifest"] == stress.stream.PIN and data["sites"] == names
    distances = {}
    for path, first, period, _, joint, reply, _, delta, count in data["returns"]:
        if set(path) <= set(LINE):
            assert first + count * period == joint == reply and abs(delta) > 0.15
            distances[path[0], path[-1]] = count
    assert all(
        distances[x, y] == abs(LINE.index(x) - LINE.index(y))
        for x, y in permutations(LINE, 2)
    )
    return {"manifest": data["manifest"], "line_suffix": LINE, "depths": depths}


def background(i, j):
    return tuple((i, j, 3).count(k) for k in range(4))


def shot(n, start, stop, detector, *, colour=False, strict=False):
    """One local charge (or equal-charge label) after a fresh sealed pass."""
    assert sum(n) == 3 and all(0 <= t <= len(a) for t, a in zip(n, ARMS, strict=True))
    marker, base = (2, 1) if colour else (5, 4)
    labels = [base] * 4
    labels[start] = marker
    if strict:
        assert not colour and start == 1
        labels[:2] = [0, 6]
    parked = (-3, -3, 1, 1) if colour else n
    balance = np.cumsum([law.Q[a] + p for a, p in zip(labels, parked, strict=True)])
    assert balance[3] == 0
    initial = [labels[SLOTS.index(k)] for k in range(4)]
    state = law.primary(initial, EDGES, balance[:3])
    assert len(state) == (4 if strict else 1)
    for word, field, _ in state:
        sector = law.Sector(EDGES, dict(enumerate(word)), field)
        assert sector.layers == ((0,), (1,), (2,))
        assert [-sector.exterior[i] for i in SLOTS] == list(parked)
    # Independent setup copies. No continuing trial contains this measurement.
    for (word, field), prob in law.distribution(state).items():
        assert prob == (0.5 if strict else 1.0)
        charges = [law.Q[word[i]] for i in SLOTS]
        np.testing.assert_array_equal(np.cumsum(np.add(charges, parked))[:3], field)
    out = law.distribution(law.release(state, EDGES, stop))
    return float(
        sum(p for (word, _), p in out.items() if word[SLOTS[detector]] == marker)
    )


def early(n, colour=False):
    return [shot(n, j + 1, j + 1, j, colour=colour) for j in range(3)]


def inputs():
    return {
        "colour": early(ROOT, colour=True),
        "vertex": [early(background(i, i)) for i in range(4)],
        "midpoint": [early(background(i, 3)) for i in range(3)],
        "late": shot(ROOT, 0, 6, 2),
    }


def magnitude(p, g):
    """Invert p = g^2 sinc^2(w), w >= g, using the observed large rate."""
    assert (g / np.pi) ** 2 < p <= sin(g) ** 2 + 1e-13
    lo, hi = g, np.pi
    for _ in range(52):
        w = (lo + hi) / 2
        if (g * sin(w) / w) ** 2 > p:
            lo = w
        else:
            hi = w
    return sqrt((hi / g) ** 2 - 1)


def forecast(t, g, lists, strict=False):
    """Remove a single scalar. Keep the same diagonal at each of the three stops."""
    levels = np.r_[0, np.cumsum(-2 * t)]
    u = np.eye(4)
    for j in range(3):
        d = np.zeros(4)
        d[j : j + 2] = (1, -1)
        u = expm(-1j * g[j] * (np.diag(levels) + np.outer(d, d))) @ u
    v = np.linalg.matrix_power(u, lists)[2]
    return float(abs((v[1] - v[0]) / sqrt(2) if strict else v[0]) ** 2)


def inverse(data):
    g = np.array([asin(sqrt(q)) for q in data["colour"]])

    def decode(key):
        return np.array(
            [
                [magnitude(p, angle) for p, angle in zip(row, g, strict=True)]
                for row in data[key]
            ]
        )

    v, m = decode("vertex"), decode("midpoint")
    sign_test = [forecast(v[3] * s, g, 2) for s in SIGNS]
    close = [
        s
        for s, p in zip(SIGNS, sign_test, strict=True)
        if abs(p - data["late"]) < 0.002
    ]
    [sign] = close
    # A midpoint resolves the sign of the product with the reference value.
    relative = np.sign(4 * m**2 - v[:3] ** 2 - v[3] ** 2)
    v[:3] *= relative
    v *= sign
    matrix = np.diff(v, axis=0).T / 6
    return g, v, matrix, sign_test


def report():
    reg = registration()
    data = inputs()
    g, v, response, hypotheses = inverse(data)
    # Only arm 1 now supplies all three charges. No interpolation of the rates.
    held = 1.5 * v[1] - 0.5 * v[3]
    rival = np.eye(3) - (np.eye(3, k=1) + np.eye(3, k=-1)) / 4
    s = np.cumsum(CHECK)[:3]
    changed = v[3] - np.trace(response) * (rival @ s)
    incidence = np.diff(np.eye(4), axis=0)
    values, modes = np.linalg.eigh(incidence @ incidence.T)
    return {
        **reg,
        "inputs": data,
        "sign_predictions": hypotheses,
        "angles": g.tolist(),
        "K_over_g": response.tolist(),
        "scales_squared": values.tolist(),
        "mode_matrix": (modes.T @ response @ modes).tolist(),
        "held": {
            "predict": forecast(held, g, 3, strict=True),
            "strict": shot(CHECK, 1, 9, 2, strict=True),
            "rival": forecast(changed, g, 3, strict=True),
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
