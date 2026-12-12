"""Replay the named marks, solve the floating problem and test timing controls."""

from fractions import Fraction as F
import gzip
import json

import networkx as nx
import numpy as np
import pytest

from . import read as r


@pytest.fixture(scope="module")
def frozen():
    record = json.loads((r.HERE / "record.json").read_bytes())
    marks = json.loads(gzip.decompress((r.HERE / "marks.json.gz").read_bytes()))
    return record, marks, r.pilot.geometry()


def test_receipts(frozen):
    record, marks, _ = frozen
    actual = []
    assert r.read(marks=actual) == record and actual == marks
    assert [len(items) for items in actual] == [643, 555, 599]
    a, b, c = record["launches"]
    assert [a["reference"], b["reference"]] == ["1", "43/45"]
    assert [a["fourth"], b["fourth"]] == ["24", "45388/1935"]
    assert c["bypass"][0] == [1597151107, 1597151104, 1, 3] and "work" not in c


def test_reverse(frozen):
    record, marks, data = frozen
    _, cols, n, _, _, _, _, _, _ = data
    for src, stamp in zip(record["launches"], marks, strict=True):
        home = tuple(src["port"])
        assert min(abs(F(t[4])) for t in stamp) > F(2, 10**9)
        for t in range(1, 7):
            u, j, a, b, local, answer, now, late = next(z for z in stamp if z[1] == t)
            sign = r.contacts(data[6], home, (a, b))
            out = [
                s.get(home, 0) * (1 if home[0] == r.HOME else -1)
                for s in r.pilot.direct(cols, n, {(a, b): sign}, t)
            ]
            assert ([0] * j + out) == [0] * (now - 1) + [F(answer)]
            assert ([0] * (j + 1) + out) == [0] * (late - 1) + [F(answer)]
            assert abs(F(local)) == abs(F(answer))
            assert all(not x for x in r.pilot.direct(cols, n, {}, t))


def test_reference_bounds():
    v = F(1, 12) + F(1, 20) + F(1, 30)
    assert v == F(1, 6)
    assert 1 / v + 1 / (v - F(1, 12)) + 30 == 48
    assert 2 * (F(1, 36) + F(1, 5 * 48)) == F(23, 360) < F(1, 15)
    assert F(1, 5) + F(1, 15) + F(1, 28) + F(1, 15) > F(94, 255)


def test_passive_neighbours(frozen):
    record, marks, data = frozen
    g = data[6]
    for src, stamp in zip(record["launches"][:2], marks[:2], strict=True):
        # An independent Dirichlet solve using only the timed terminals.
        times = {v: 0 for v in src["port"]}
        times.update({s[0]: s[1] for s in stamp})
        for j, (lo, hi) in enumerate(((1, 2), (2, 3), (3, 4), (4, 6))):
            pos = {v for v, t in times.items() if t == lo}
            neg = {v for v, t in times.items() if t == hi}
            volts = {u: float(u in pos) for u in pos | neg}
            for group in nx.connected_components(g.subgraph(set(g) - set(volts))):
                sides = set(nx.node_boundary(g, group))
                assert sides
                if sides <= pos or sides <= neg:
                    volts.update(dict.fromkeys(group, float(sides <= pos)))
                    continue
                assert not any(
                    any(w not in data[5] and code != 3 for w, _, code in data[5][u])
                    for u in group
                )
                owners = sorted(group)
                A = np.array(
                    [
                        [
                            (len(g[u]) if u == v else -int(g.has_edge(u, v)))
                            for v in owners
                        ]
                        for u in owners
                    ]
                )
                rhs = np.array([len(set(g[u]) & pos) for u in owners])
                sol = np.linalg.solve(A, rhs)
                assert max(abs(A @ sol - rhs)) < 1e-12
                volts.update(zip(owners, sol, strict=True))
            energy = sum((volts[u] - volts[v]) ** 2 for u, v in g.edges)
            if j < 3:
                assert abs(energy - src["work"][j]["conductance"]) < 1e-11
            else:
                expected = (
                    11.755473532315 if src["reference"] == "1" else 11.739263186038
                )
                assert abs(energy - expected) < 1e-10
                assert 0 < energy < float(F(src["bound"]["upper"][-1])) < 15


def test_inverse_controls():
    from .invert import example, controls, solve

    samples = controls()
    assert samples == json.loads((r.HERE / "controls.json").read_bytes())
    assert {t["expected"]["Lambda"] for t in samples} == {0.0, 0.02, -0.03, 0.015625}
    for sample in samples:
        assert sample["recovered"] == sample["expected"]
    # Change price units after rounding, before the inverse.
    sample = example(0.4, 0.02, 1.0)
    for gain in (0.005, 1.0, 270.0):
        answer = solve([gain * z for z in sample["widths"]], sample["times"])
        assert abs(answer["Lambda"] - 0.02) < 1e-9
        assert abs(answer["mass"] - 0.4) < 1e-9
        assert abs(answer["radius"] - 2) < 1e-9
        assert abs(answer["next_time"] - sample["expected"]["next_time"]) < 1e-7
    with pytest.raises(ValueError):
        solve([1, 1, 1, 1, 1], [1, 1, 1, 1])


def test_quadratic_references():
    from math import atan, sqrt

    h = atan(sqrt(2 / 43))
    shift = F(94, 255)
    width = 2 * sqrt(86) / 255
    v = F(0)
    for cost, t in ((F(1, 5), 1), (F(1, 15), 1), (F(1, 28), 1), (F(1935, 45388), 2)):
        start = atan((v - shift) / width)
        v += cost
        finish = atan((v - shift) / width)
        assert abs(finish - start - t * h) < 1e-14
    v = F(0)
    for m, t in ((12, 1), (20, 1), (30, 1), (24, 2)):
        after = v + F(1, m)
        assert 1 / (F(1, 3) - after) - 1 / (F(1, 3) - v) == t
        v = after
