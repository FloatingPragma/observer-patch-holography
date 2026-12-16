"""Geometry, energy certificates and late readings on the two signed gates."""

from copy import deepcopy
from fractions import Fraction as F

import numpy as np
import pytest

from .. import exterior, read
from . import certificate, plate, returns, sphere


@pytest.fixture(scope="module")
def bank():
    return plate.apparatus()


def test_surface_development(bank):
    chart, gates, patch = bank
    assert (len(chart.rows), len(patch.points), len(patch.faces)) == (545, 313, 123)
    assert (len(patch.status), sum(patch.status.values())) == (857, 754)
    assert patch.gates == (((0, 0), (1, 0)), ((-1, 0), (-2, 0)))
    broken = deepcopy(chart)
    broken.rows[gates[0][1]].reverse()
    with pytest.raises(ValueError):
        plate.unfold(broken, gates)
    with pytest.raises(ValueError, match="clearance"):
        plate.extend(patch, 28)


@pytest.mark.parametrize("level", [0, 1, 2])
def test_compression_and_direct_seams(level):
    full = sphere.build(level)
    root = np.sqrt(full.area)
    original = np.linalg.eigvalsh(full.lap.toarray()/root[:, None]/root)
    for seed in (None, 31, 37, 2026120202):
        s = sphere.build(level, seed=seed)
        owner = s.group
        c = np.zeros((len(s.area), len(s.i)))
        col = np.arange(len(s.i))
        c[owner[s.i], col] += 1
        c[owner[s.j], col] -= 1
        assert np.array_equal(c @ c.T, s.lap.toarray())
        assert np.isclose(sum(s.area), 10*4**level)
        b = c/np.sqrt(s.area[:, None])
        face = np.linalg.eigvalsh(b @ b.T)
        assert np.all(face >= original[:len(face)]-2e-12)
        assert face[-1] < 9+2e-12
        vals, vecs = np.linalg.eigh(b.T @ b)
        live = vals > 1e-10
        np.testing.assert_allclose(vals[live], face[1:], atol=2e-12, rtol=0)
        lam = vals[live]
        cost = vecs[:, live]**2 @ (.25/np.sqrt(lam*(1-lam/36)))
        bound = np.sum(1/np.sqrt(original[1:]))/(2*np.sqrt(3))
        assert cost.sum() <= bound
        assert bound/len(cost) < sphere.mean_bound(level)
    assert sphere.mean_bound(202) < .136083


def test_static_witnesses(bank):
    chart, gates, patch = bank
    universal = exterior.certify(chart, gates)
    data = certificate.bounds(plate.extend(patch, 64, periodic=False), 64)
    for key, floor in zip(read.LOAD, (67, 42, 110), strict=True):
        row = data[key]
        j = sum(map(abs, read.LOAD[key]))
        lo, hi = universal[key]["static"]
        assert lo < (j-row["upper"])/12 <= (j-row["lower"])/12 < hi
        gap = -row["centre"]-F(floor, 100)
        assert gap > 0 and 0 < row["radius2"] < gap**2
    # A missing drive cannot certify any dipole.
    s = plate.extend(patch, 36, periodic=False)
    s.current[:, 0] = 0
    with pytest.raises(ValueError, match="unresolved"):
        certificate.bounds(s, 36)


def test_periodic_slope_predictions(bank):
    chart, gates, patch = bank
    records = returns.measured(chart, gates)
    rows = {side: [returns.compare(side, patch, records, volume)
                   for volume in (False, True)] for side in (32, 48, 64)}
    for key in read.LOAD:
        p, q = [[rows[n][kind][key] for n in rows] for kind in (0, 1)]
        assert p[0] < p[1] < p[2] and q[0] < q[1] < q[2]
        assert p[2]-p[0] > q[2]-q[0] > 0


def test_inner_operator_and_memories(bank):
    chart, gates, patch = bank
    records = returns.measured(chart, gates)
    L, rim, current, area = exterior.network(chart, gates)
    saved = []
    for layer, sheet in enumerate([
        plate.extend(patch, 32), plate.extend(patch, 32, volume=True),
        sphere.build(5, patch), sphere.build(5, patch, seed=2026120202),
    ]):
        if layer < 2:
            index = [sheet.group[(x+16)*32+y+16] for x, y in
                     (next(iter(face)) for face in patch.faces)]
            assert np.array_equal(sheet.lap[index][:, index].toarray(), L+np.diag(rim))
            assert np.array_equal(sheet.current[index], current)
            assert np.array_equal(sheet.area[index], area)
        data = returns.histories(sheet, 3)
        seen = returns.memory(sheet)
        direct = returns.response(sheet, 1/256)
        for key, sign in read.LOAD.items():
            assert np.max(abs(data @ sign-records[key])) < 1e-11
            val, err = seen[key]
            assert abs(val-direct[key]) < err < 5.15e-6
        saved.append(seen)
    for key in read.LOAD:
        ordered = [saved[k][key] for k in (1, 0, 3, 2)]
        for (lo, a), (hi, b) in zip(ordered, ordered[1:]):
            assert lo+a < hi-b
