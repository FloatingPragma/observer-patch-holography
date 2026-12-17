"""Independent sign, clock and selection checks for the two-marker experiment."""

import json
from itertools import product
from math import atan, cos, pi, sin, sqrt, tan
import os
from pathlib import Path

import numpy as np
import pytest

from . import apparatus as a, meters as m, release as r


def record():
    return json.loads(m.OUTPUT.read_bytes())


def test_replay():
    assert m.render(m.experiment()) == m.OUTPUT.read_text(encoding="utf-8")


def test_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to repeat the independent sign and clock questions")
    assert m.experiment(Path(root)) == record()


def test_sign_filter_on_every_input():
    # Expand all sixteen paths, including equal labels. Full routed swaps
    # only permute seats. Each single visit gives (1-i)/2 times I+iS.
    for i, j in a.EDGES[:7]:
        for x, y in product((1, 2, 5), repeat=2):
            word = list(range(10, 20))
            word[i], word[j], word[8:] = x, y, [3, 3]
            amps = {}
            for bits in product((0, 1), repeat=4):
                branches = iter(bits)
                w = word.copy()
                for k, n in m.helper(i, j):
                    assert n in (1, 2)
                    if n == 2 or next(branches):
                        u, v = a.EDGES[k]
                        w[u], w[v] = w[v], w[u]
                if w[8:] == [3, 3]:
                    z = tuple(w)
                    amps[z] = amps.get(z, 0) - 1j**sum(bits)/4
            swapped = word.copy()
            swapped[i], swapped[j] = y, x
            target = {} if x == y else {tuple(word): 0.25j, tuple(swapped): -0.25j}
            assert {k: v for k, v in amps.items() if v} == target


def test_independent_fringe():
    k, d = pi/4, 1/216
    w = sqrt(k*k+d*d)
    p = (k*sin(w)/w)**2
    phi = 2*atan(d*tan(w)/w)
    exact = dict(pulse=p, copied=2*p*(1-p))
    for key, n in (("zero", 0), ("one", 4), ("report", 2)):
        exact[key] = 4*p*(1-p)*cos((phi+n/108)/2)**2
    for key, value in m.fringe().items():
        assert abs(value-exact[key]) < 1e-14
    for row in record()["counts"].values():
        for key, value in exact.items():
            low, _, high = m.rate(m.TIME, row["fringe"][key])
            assert low <= value <= high
        two = m.charge(row, "report")
        four = m.charge(row, "one")
        for interval, n in ((two, 2), (four, 4)):
            assert interval[0] < n/108 < interval[2]
        ratio = four/two[::-1]
        assert 1.98 < ratio[0] < 2 < ratio[2] < 2.02


def test_recorded_actions():
    data = json.loads(r.OUTPUT.read_bytes())["balanced"]
    doc = record()
    assert doc["manifest"] == a.registration()["manifest"]
    assert doc["trials"] == [m.SIGN, m.TIME]
    for name, weight in zip(m.NAMES, (0, 1, 1, 0.5, 0.5), strict=True):
        row = doc["counts"][name]
        if weight == 0.5:
            assert m.common_rate_bound(data, row, name) > 18000
        for tag, layers in m.PATHS.items():
            result = m.work(row, tag)
            assert result[0] <= weight <= result[2] and result[2]-result[0] < 0.0015
            for counts, k in zip(row["signs"][tag], sum(layers, ()), strict=True):
                expected = weight/16 if k % 2 == 0 else 0
                low, _, high = m.rate(m.SIGN, counts)
                assert low <= expected <= high
            if weight == 0.5:
                lo, _, hi = m.pilot(data, name, tag)
                assert 1.569 < lo < pi/2 < hi < 1.573


def test_selection():
    data = json.loads(r.OUTPUT.read_bytes())["balanced"]
    ratios, cost = m.admission(data)
    for (lo, _, hi), target in zip(ratios, (3/56, 1/14), strict=True):
        assert lo < target < hi < 0.08
    assert 335 < cost[0] < 256/7+512/3+128 < cost[2] < 336


def test_bad_records():
    with pytest.raises(ValueError):
        m.rate(10, [2, 9])
    with pytest.raises(ValueError):
        m.work({"signs": {"one": []}}, "one")
    with pytest.raises(ValueError):
        m.admission({"helpers": {k: [0] for k in m.NAMES[:3]}})
