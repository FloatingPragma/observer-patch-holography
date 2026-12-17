"""Independent propagation and changes invisible on the first two stops."""

import json
from copy import deepcopy
from itertools import pairwise

import numpy as np
import pytest
from scipy.sparse import lil_matrix

from . import seam_return as sr
from .test_motion import same, saved

P = saved("seam_return_signs")
EARLY = saved("seam_ruler_signs")


def test_receipt():
    r = sr.make()
    same(r, saved("seam_return"))
    assert r["per_bin_union"] < 2.31e-11
    assert r["opposite_error"] < 1.8e-8
    assert max(o["max_error"] for o in r["panels"]) < 9.35e-7


def apparatus():
    raw = json.loads((sr.HERE / "outer_chart.json").read_bytes())["support"]
    a = np.asarray(raw["areas"], float)
    e = raw["field"]
    C = lil_matrix((len(e), len(a)))
    idx = {}
    for j, (x, _, y, _, b, c) in enumerate(e):
        idx[str(x), str(y)] = j, -1
        idx[str(y), str(x)] = j, 1
        C[j, b] = 1
        if c >= 0:
            C[j, c] = -1
    V = np.zeros((len(e), 10))
    for i, p in enumerate(EARLY["tours"]):
        for x, y in pairwise(p + p[:1]):
            j, s = idx[x, y]
            V[j, i] += s
    target, sign = idx[tuple(p["home"] for p in P["panels"])]
    d = np.zeros(len(e))
    d[target] = -sign
    return C.tocsr(), V, d, a


def propagate(C, V, d, a):
    # Simulate each original launch and the six-lap one together,
    # with two independent free shears. No fitted scalar comparisons.
    drive = V @ P["laps"]
    E = np.column_stack([V, drive])
    F = np.zeros((len(a), 11))
    old = []
    total = []
    for _ in range(9):
        old.append(d @ E[:, :10])
        total.append(V.T @ E[:, -1])
        F -= C.T @ E / 3
        E += C @ (F / a[:, None]) / 3
    return np.array(old), np.array(total)


def test_signed_recurrence():
    C, V, d, a = apparatus()
    direct, aux = propagate(C, V, d, a)
    assert max(abs(direct[3] - sr.make()["panels"][0]["prediction"])) < 6 * sr.UNIT / 81
    # Preserve the two central tours and their neighbours. No assumption
    # of spatial homogeneity beyond the measured data enters the relation.
    outside = ~(np.max(abs(C.T @ V), axis=1) == 6)
    alternate = a.copy()
    alternate[outside] = 1
    other, other_aux = propagate(C, V, d, alternate)
    assert np.max(abs(direct[:3] - other[:3])) < 1e-13
    assert sum(abs(direct[3] - other[3]) > 2 * sr.UNIT) == 5
    assert np.max(abs(aux[1] - other_aux[1])) > 0.1
    random = a.copy()
    random[outside] = np.random.default_rng(1607).integers(1, 8, sum(outside))
    for y, z in [(direct, aux), (other, other_aux), propagate(C, V, d, random)]:
        m = np.vstack([y[0], y])
        for i in range(1, len(y) - 2):
            a0, b, c, h, e = m[i - 1 : i + 4]
            p = 4 * h - 6 * c + 4 * b - a0 + (z[i] - 63 * (h - 2 * c + b)) / 81
            assert max(abs(p - e)) < 1e-12


def test_sign_and_physical_clock():
    panel = deepcopy(P["panels"][0])
    rec = EARLY["receivers"][0]
    cal = rec["calibration"]
    earlier, _ = sr.earlier(rec)
    V, one = sr.decode(EARLY["tours"], panel, cal)
    with pytest.raises(ValueError, match="orientation"):
        sr.forecast(EARLY["tours"], earlier, V, one, P["laps"][::-1])
    earlier[2, 1] += 0.001
    with pytest.raises(ValueError, match="Second coefficient"):
        sr.infer(V.T @ V, earlier)
    panel["clock"][1] = panel["clock"][0]
    with pytest.raises(ValueError, match="Passive pilot"):
        sr.decode(EARLY["tours"], panel, cal)


def test_last_stop_cannot_change_prediction():
    rec = deepcopy(EARLY["receivers"][0])
    before, read = sr.earlier(rec)
    y = read()
    zero = rec["calibration"]["passive"][0]
    late = max(
        rec["series"],
        key=lambda s: sr.base.ct.centre(sr.base.ct.difference(s["clock"], zero)),
    )
    for pair in late["circuits"]:
        pair.reverse()
    check, reversed_read = sr.earlier(rec)
    assert np.array_equal(before, check)
    assert np.max(abs(reversed_read() + y)) < 1e-14
    assert np.max(abs(reversed_read() - y)) > 0.01
