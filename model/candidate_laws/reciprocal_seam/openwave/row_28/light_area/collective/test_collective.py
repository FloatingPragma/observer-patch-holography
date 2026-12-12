"""Control the survey, source, aperture and the two independent optimality bounds."""

from fractions import Fraction as Q
from functools import cache
import json
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    measure as m,
    cover,
    pilot,
    single,
)


def saved(name):
    return json.loads((pilot.HERE / name).read_bytes())


@cache
def data():
    return pilot.geometry()


def test_certificates():
    assert m.record() == saved("record.json")


def test_pair_rounding():
    assert cover.record(data()) == saved("cover.json")
    a = saved("cover.json")["arrivals"]
    assert a[10][-2] > a[11][-1] > a[9][-1]
    # Sum the group extrema directly without using exact area counts.
    assert sum(row[-2] for row in a) > 162 * a[0][-1]


def test_single_then_pair():
    k, receipt = single.observation(data())
    assert receipt == saved("single.json")
    pilot_k, _ = pilot.observe(data())
    assert len(pilot_k) == 878 and all(k[i] == a for i, a in pilot_k.items())
    assert sum(row[1] for row in receipt["second"]["matched"]) == 15600


def test_twelve_insufficient():
    _, cols, n, *_ = data()
    d = {single.SOURCE: -1}
    a = [d, *pilot.direct(cols, n, d, 13)]
    reached = {
        i
        for i, col in enumerate(cols)
        if any(sum(w * t.get(e, 0) for e, w in col.items()) for t in a[:12])
    }
    missed = set(range(len(n))) - reached
    assert len(missed) == 111
    j = min(missed)
    changed = list(n)
    changed[j] *= 2
    b = [d, *pilot.direct(cols, changed, d, 13)]
    assert a[:13] == b[:13]
    ka, _ = single.decoder(cols, a)
    kb, _ = single.decoder(cols, b)
    assert ka[j] == 2 * kb[j]
    assert {i for i in ka if ka[i] != kb[i]} == {j}
    # An inconsistent sign on a shared non-bridge must be visible.
    b[2] = b[2].copy()
    b[2][single.SOURCE] *= -1
    with pytest.raises(AssertionError):
        single.decoder(cols, b)


def test_certificate_in_edge_variables():
    _, cols, _, depth, _, rows, graph, parts, sites = data()
    orient = m.frame(rows, graph, 1597151106)
    for d, entry in enumerate(saved("record.json")["windows"], 1):
        keep = [u for u in sites if max(depth[j] for j in parts[u].values()) <= d]
        D, c, W, _, _ = m.slots(rows, keep, orient, parts, cols)
        # Orthogonal projection under the reciprocal multiplicity norm.
        L = D.multiply(1 / c) @ D.T
        field = W - (D.T @ spsolve(L, D @ W)) / c[:, None]
        np.testing.assert_allclose(D @ field, 0, atol=1e-10)
        v = (field.T * c) @ field / len(keep)
        P = 1.5 * np.sqrt(np.linalg.det(v))
        lo, hi = entry["area_billionths"]
        assert lo < P * 10**9 < hi


def test_noise_and_coherent_scale():
    _, cols, n, _, _, _, _, _, _ = data()
    true = saved("single.json")["inversion"]
    t0 = {single.SOURCE: -1}
    # An independent inversion uses one predecessor and first arrival only.
    k = {}
    first = {}
    for t, x in enumerate([t0, *pilot.direct(cols, n, t0, 13)]):
        if t == 0:
            last = old = t0
            continue
        y = [sum(w * last.get(e, 0) for e, w in col.items()) for col in cols]
        sides = pilot.signs(cols)
        for i, v in enumerate(y):
            if not v or i in k:
                continue
            e = min(
                e
                for e in cols[i]
                if len(sides[e]) == 2
                and all(j == i or j in k or not y[j] for j in sides[e])
            )
            other = sum(w * k.get(j, 0) * y[j] for j, w in sides[e].items() if j != i)
            k[i] = -Q(
                (x.get(e, 0) - 2 * last.get(e, 0) + old.get(e, 0) + other) * cols[i][e],
                v,
            )
            first[i] = abs(v)
        old, last = last, x
    assert min(first.values()) == Q(true["smallest_first"])
    assert len(k) == 1059 and all(k[i] * n[i] == Q(2, 3) for i in k)
    assert Q(true["relative_error"]) < Q("0.000052")
    # Homogeneous optical calibration needs a different clock conversion.
    lo, hi = saved("record.json")["windows"][-1]["area_billionths"]
    assert (
        Q(hi, 10**9) * Q("1.03339") ** 2
        < Q("1.6309682414")
        < Q(lo, 10**9) * Q("1.03340") ** 2
    )
