"""Audit the endpoint table from the native signs, independent of the run sampler."""

from collections import Counter
import json

import pytest
import sympy as sp

from ..janus import law as native, network
from . import reader, trial


def response(same):
    result = sp.zeros(12)
    peer = network.levels()[0][0].across.tolist()[0][0]
    for p in network.ports:
        for q in network.ports:
            if native.aligned(p, q) != same:
                continue
            for u in network.ports:
                page = native.service(0, 0, peer, p, q, u)
                j = network.pole(q, page.w)
                a, b = native.weight(q, u)
                result[p, j] += (a + b*sp.sqrt(5)) / (40*(2 if same else 10))
    return result.expand()


def test_inverse():
    unit, uniform = sp.eye(12), sp.ones(12)/12
    vector = sp.Matrix([
        [1 if i == j else -1 if i == network.opp[j] else network.side(i, j)/sp.sqrt(5)
         for j in network.ports] for i in network.ports
    ])/4
    other = unit - uniform - vector
    assert (vector**2).expand() == vector
    assert vector*uniform == sp.zeros(12) and sp.trace(vector) == 3
    assert response(True) == unit
    oblique = response(False)
    assert (oblique - uniform - vector/5 + other/5).expand() == sp.zeros(12)
    ordinary = (unit + 5*oblique)/6
    assert (ordinary - unit + 2*vector/3 + other).expand() == sp.zeros(12)

    s = sp.Symbol("s")
    x, y = (1+4*s)/5, (6*s-1)/5
    assert sp.factor(x**3-y**2) == 4*(s-1)**2*(16*s-1)/125
    assert y.subs(s, sp.Rational(1,16)) < 0
    single = (unit + 15*oblique)/16
    long = (single**2).expand()
    assert long == uniform + vector/16 + other/64
    short = (unit/6 + 5*oblique/16 + 25*(oblique**2)/48).expand()
    assert short == uniform + vector/4 + other/8
    assert (short**2).expand() == long
    assert (single - short + other/4).expand() == sp.zeros(12)


@pytest.mark.parametrize("arm", trial.ARMS)
@pytest.mark.parametrize("level", [0, 1])
def test_settlements(arm, level):
    saved = json.loads(trial.RECORD.read_text(encoding="utf-8"))[level][arm]
    assert trial.release(level, arm) == saved
    assert sum(sum(row.values()) for row in saved["scores"].values()) == (
        saved["count"] * (20, 80)[level] * (5, 11)[level]
    )
    for key, tally in saved["scores"].items():
        if tally:
            assert all(row[-1] for row in reader.compare(tally, key == "short", arm == "control"))
    if arm == "source":
        assert saved["shared"] == (
            {"1": "SSSSS", "10": "LLSSL"} if not level else
            {"3": "SSSSSSSSSSS", "4": "SSSLLLLLLSL"}
        )
    elif arm == "empty":
        assert all(set(s) == {"L"} for s in saved["shared"].values())


def test_angular_control():
    data = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    for summary in data:
        estimates = []
        for arm in ("free", "control"):
            counts = Counter(summary[arm]["scores"]["short"])
            estimates.append(list(reader.compare(counts, True, arm == "control")))
        normal, control = estimates
        assert normal[1][1] - normal[1][3] > 0
        assert control[1][1] + control[1][3] < 0
