"""Reconstruct every occupied station's lineage backwards on receiver 1279."""

from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from . import audit_waiting, surveys
from ...chime import sphere

HERE = Path(__file__).parent
HOMES = audit_waiting.HOMES


def previous(words, appointments, t, home, load):
    """Return one home per close, newest first, ending at the previous station.

    Stop without assigning an earlier parent at either a collision or the
    beginning of the observation window. A contact crossed backwards resumes
    at the preceding slot in the other participant's local order.
    """
    assert load in (0, 2)
    path = [home]
    while t > 0:
        pos = 2
        while pos >= 0:
            word = int(words[home, t, pos])
            a, b, x, y = (word // power % 3 for power in (27, 9, 3, 1))
            assert x == load and a + b == x + y
            peer = int(appointments[t, home, pos])
            reverse = list(appointments[t, peer]).index(home)
            mirror = int(words[peer, t, reverse])
            assert mirror == 27 * b + 9 * a + 3 * y + x
            if a != 1 and b != 1:
                return None
            assert y == 1
            if a == 1:
                assert b == load
                home, pos = peer, reverse
            else:
                assert a == load
            pos -= 1
        t -= 1
        assert words[home, t, 2] // 3 % 3 == load
        path.append(home)
        if home in HOMES:
            return path
    return None


def lineage(info, tape, end):
    words = sphere._codes(info).reshape(len(info["faces"]), info["passes"], 3)
    q = (words[list(HOMES), :end, -1].T // 3 % 3).astype(int) - 1
    parent = np.full((end, len(HOMES), 2), -1, dtype="<i2")
    origin = {}
    paths = []
    for t in range(end):
        for i, home in enumerate(HOMES):
            sign = int(q[t, i])
            if not sign:
                continue
            nodes = previous(words, tape["lab"], t, home, sign + 1)
            if nodes is None:
                origin[t, i] = (t, i)
                continue
            j = HOMES.index(nodes[-1])
            s = t + 1 - len(nodes)
            assert q[s, j] == sign and s < t
            parent[t, i] = s, j
            origin[t, i] = origin[s, j]
            if i != j:
                path = np.array(nodes[::-1], dtype="<i2")
                assert len(path) == t - s + 1
                assert not set(path[1:-1]).intersection(HOMES)
                paths.append(
                    (j, s + 1, i, t + 1, sign, sha256(path.tobytes()).hexdigest())
                )
    return q, parent, origin, paths


def electrical(q, info, tape, critical):
    """Station-centred contrasts with a separate intercept at each location."""
    sides = {}
    for i, tri in enumerate(info["faces"]):
        for a, b in zip(tri, tri[1:] + tri[:1], strict=True):
            sides.setdefault(tuple(sorted((a, b))), []).append(i)
    addr = [[] for _ in HOMES]
    for col, key in enumerate(sorted(sides)):
        a, b = sides[key]
        assert a < b and not (a in HOMES and b in HOMES)
        if a in HOMES:
            addr[HOMES.index(a)].append((col, 1))
        if b in HOMES:
            addr[HOMES.index(b)].append((col, -1))
    assert len({col for row in addr for col, _ in row}) == 15
    n = len(q) - 1
    xx = np.zeros((2, 2))
    xy = np.zeros(2)
    for i, contacts in enumerate(addr):
        assert len(contacts) == 3
        y = sum(
            sign * tape[k][1 : n + 1, col] / 2
            for col, sign in contacts
            for k in ("lo", "hi")
        )
        plus = q[:n, i] == 1
        minus = q[:n, i] == -1
        counts = np.array([plus.sum(), -minus.sum()])
        xx += np.diag(abs(counts)) - np.outer(counts, counts) / n
        xy += np.array([fsum(y[plus]), -fsum(y[minus])]) - counts * fsum(y) / n
    weight = xx.sum()
    contrast = xy.sum()
    z = abs(contrast) / (3 * sqrt(weight))
    result = dict(
        contrast=contrast,
        weight=weight,
        se=3 / sqrt(weight),
        gain=contrast / weight,
        conditional_focus=2 * max(0, z - critical) ** 2,
    )
    if np.linalg.matrix_rank(xx) == 2:
        solution = np.linalg.solve(xx, xy)
        determinant = xx[0, 0] * xx[1, 1] - xx[0, 1] ** 2
        result.update(
            signed=solution, errors=3 * np.sqrt(np.diag(xx)[::-1] / determinant)
        )
    return result


def check(info, tape, row, chart, critical, name):
    end = row["end"]
    q, parents, roots, paths = lineage(info, tape, end)
    assert sha256(parents.tobytes()).hexdigest() == row["parent"]
    assert (q == 1).sum(0).tolist() == row["plus"]
    assert (q == -1).sum(0).tolist() == row["minus"]
    calculated = electrical(q, info, tape, critical)
    assert calculated.keys() == row["electric"].keys()
    for key, value in calculated.items():
        np.testing.assert_allclose(value, row["electric"][key], atol=1e-10, rtol=1e-10)
    for j, n, i, m, sign, digest in paths:
        print(name, HOMES[j], n, HOMES[i], m, sign, digest, flush=True)
    table = audit_waiting.backward(info, tape, end)
    assert sha256(table.tobytes()).hexdigest() == chart["table"]
    model = chart["fit"]["models"][2]
    radius = audit_waiting.radii(model, 3)
    static, growing = [audit_waiting.predict(radius, model["wait"], a) for a in (0, -1)]
    recorded = []
    for j, n, i, m, sign, _ in paths:
        first = int(table[n - 1, j, i])
        assert first <= m
        recorded.append(
            [
                HOMES[j],
                n,
                HOMES[i],
                m,
                sign,
                first,
                static(n, (j, i))[0],
                growing(n, (j, i))[0],
            ]
        )
    assert recorded == row["passages"]
    early = []
    for t, matrix in enumerate(table):
        for i, j in audit_waiting.DIRECTIONS:
            f = int(matrix[i, j])
            if f > end or f >= growing(t + 1, (i, j))[0]:
                continue
            common = (t, i) in roots and roots[t, i] == roots.get((f - 1, j))
            early.append(
                [HOMES[i], t + 1, HOMES[j], f, int(q[t, i]), int(q[f - 1, j]), common]
            )
    assert early == row["early"]


def run(*roots):
    saved = json.loads((HERE / "carriers.json").read_bytes())
    charts = json.loads((HERE / "waiting.json").read_bytes())
    assert saved["plan"] == sha256((HERE / "CARRIERS_PLAN.md").read_bytes()).hexdigest()
    assert charts["homes"] == saved["homes"] == list(HOMES)
    critical = norm.isf(0.01 / 24)
    assert abs(saved["z"] - critical) < 1e-12
    for (name, row), root in zip(saved["histories"].items(), roots, strict=True):
        chart = charts["histories"][name]
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == chart["manifest"] == row["manifest"]
        assert row["end"] == (900 if "later" in chart else 500)
        check(info, tape, row, chart, critical, name)
        print(
            name,
            "all backwards links, arrivals and electric estimates match",
            flush=True,
        )
        del info, tape


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
