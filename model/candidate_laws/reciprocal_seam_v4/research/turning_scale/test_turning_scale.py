"""Check direct position transport, finite-count bounds and the scope of the lifts."""

import json
from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm

from ..charged_words import words
from ..two_lane import counts, guide, reader, supply
from . import arrival, frame, joint, locality, meter, predict, source, witness
from .__main__ import replay


@pytest.fixture(scope="module")
def result():
    return replay()


def test_positive_comparisons_and_spectrum():
    physical = np.zeros((256, 256), complex)
    for u in frame.physical():
        eye = np.eye(256)
        assert np.linalg.norm(u @ u.conj().T-eye) < 1e-12
        z = (eye+u)/2
        physical += guide.RATE*z.conj().T @ z
    values = np.linalg.eigvalsh(physical)-7*frame.G
    assert np.isclose(values[128], frame.G)
    assert np.isclose(values[127], -frame.G)
    assert np.count_nonzero(np.isclose(values, frame.G)) == 2
    assert np.count_nonzero(np.isclose(values, -frame.G)) == 2
    for k in frame.GRID:
        z = frame.columns(k)
        assert np.linalg.norm(physical @ z-z @ frame.block(k)) < 1e-12
        h = frame.block(k)-7*frame.G*frame.I
        tag = frame.block(k, q=0)-7*frame.G*frame.I
        assert np.linalg.norm(h @ h-tag @ tag-frame.G**2*frame.I) < 1e-12
        assert np.linalg.norm(frame.block(k, q=1)-frame.block(k)) < 1e-12
    assert np.linalg.norm(frame.store() @ frame.DONOR-7*frame.G*frame.DONOR) < 1e-12


def test_preparation_diagnostics():
    filled, checks, sectors = source.fill()
    assert sum(d["stocks"] for d in checks) == 128
    assert len(sectors) == 36
    for (waves, sign), rho in zip(frame.reversal_pairs(), sectors, strict=True):
        free = frame.across(waves)
        assert np.linalg.norm(sign @ free @ sign+free) < 1e-12
        e, v = np.linalg.eigh(free)
        low = v[:, e < 0]
        assert np.linalg.norm(rho-low @ low.conj().T) < 1e-11
    for c in meter.CASES:
        t = meter.transfer(c, 2)
        assert np.linalg.norm(t @ t-np.eye(5)) < 1e-12
        assert abs(meter.events(filled, c)-1) < 1e-12
    assert len({supply.price([1]*k+[0]*(256-k), limit=129) for k in (0, 127, 128, 129)}) == 1
    with pytest.raises(ValueError):
        supply.price([1]*130, limit=129)


def test_axes_are_booked_spatial_actions():
    w = words.group()
    axes = [w.first, w.second, w.third]
    units = {}
    for t, row in enumerate(w.table):
        inv = np.flatnonzero(row == w.unit)[0]
        m = np.zeros((3, 3), int)
        for j, a in enumerate(axes):
            k = w.table[t, w.table[a, inv]]
            if k in axes:
                m[axes.index(k), j] = 1
            if w.table[k, w.central] in axes:
                m[axes.index(w.table[k, w.central]), j] = -1
        if np.linalg.det(m) > .5:
            units[t] = tuple(m.ravel())
    assert len(units) == 24 and len({w.ports[t] for t in units}) == 12
    assert set(units.values()) == {tuple(a.ravel()) for a, _ in arrival.rotations()}
    assert len(list(frame.turns())) == 24


def test_covariance_in_real_space():
    # A local impulse at one address, compared with every rotated arrival.
    h = sum(frame.G*(np.eye(256)+(u+u.conj().T)/2) for u in frame.physical())
    v = np.zeros((64, 4), complex)
    v[6] = frame.port(0)
    pulse = expm(-3j*h)
    target = (pulse @ v.ravel()).reshape(64, 4)
    for a, u in arrival.rotations():
        indices = np.ravel_multi_index((a @ frame.GRID.T) % 4, (4, 4, 4))
        x = np.empty_like(v)
        x[indices] = v @ u.T
        y = (pulse @ x.ravel()).reshape(64, 4)
        assert np.linalg.norm(y[indices]-target @ u.T) < 1e-11


def test_commutant_and_robust_gap():
    matrices = np.stack((1j*frame.LEFT[0], frame.B, *frame.AXES))
    for a, b in combinations(matrices, 2):
        assert np.array_equal(a @ b, -b @ a)
    assert np.allclose(matrices @ matrices, frame.I)
    comm = np.vstack([np.kron(a, frame.I)-np.kron(frame.I, a.T)
                      for a in map(witness.reference, witness.STEPS)])
    s = np.linalg.svd(comm, compute_uv=False)
    assert s[-1] < 1e-12 and s[-2] > .44188
    # In the scalar control every local right matching and idle also works.
    shifted = np.array([3, 1, 0])
    for a, u in arrival.rotations():
        h = frame.block(shifted, scalar=True)
        assert np.allclose(h, frame.block(a @ shifted, scalar=True))
        assert np.allclose(h @ u, u @ h)
    with pytest.raises(ValueError):
        witness.bound([])


def test_charged_arm_and_counterexamples(result):
    report, data = result
    assert report["regular"] == [0, 0]
    assert report["reversed"] == [0, 240]
    assert report["rotated"] == 0 and report["omitted"] == 240
    assert len(data["regular"]) == 240
    assert len(data["rotated"]) == 24
    assert report["witness"]["anticommutator"] < .007
    assert report["scalar"]["anticommutator"] > 4
    assert report["local"]["anticommutator"] < .020
    assert report["spread"]["anticommutator"] > 4
    assert np.allclose(np.array(report["spread"]["origin"])/counts.TRIALS, .854597, atol=1e-5)
    n = counts.TRIALS
    assert report["sign"] == dict(blank=n, add=0, remove=0, pair=n)
    for term in report["reference"]:
        assert term["correct"] < 1e-12 and term["visibility"] < .98
    for c, direction in zip(meter.CASES, (1, -1, 0), strict=True):
        measurements = report["prices"][c]
        for depth, item in enumerate(measurements["bills"]):
            target = (frame.G if direction else 2*frame.G)+depth*direction/12
            assert item["accepted"][0] > .99999
            assert counts.overlap(item["all_ports"], item["price"], item["lag"], [target]*2)
            assert abs(sum(report[c]["controller"][depth])-target) < 1e-12
        if c == "pair":
            continue
        for gap in measurements["gaps"]:
            assert counts.overlap(gap, [frame.G]*2)
        charge = report[c]["charge"]
        assert counts.overlap(charge["delivered"], [-3*direction]*2)
        assert reader.half(charge["delivered"]) < .061
        assert all(lo > .97 and hi < .98 for lo, hi in charge["faces"])
        assert [x[0] for x in report[c]["route"]] == ([n, 0] if direction == 1 else [0, n])
        assert all(x[1:] == [n, n] for x in report[c]["route"])
    with pytest.raises(ValueError):
        predict.flight((0, 1, 1), 1, [-1, 1], [.7, .8])
    with pytest.raises(ValueError):
        meter.start(np.empty((64, 4, 4)), "unspecified")


def test_budget(result):
    def size(x):
        if isinstance(x, dict):
            return sum(map(size, x.values()))
        if isinstance(x, (list, tuple)):
            return sum(map(size, x))
        return 1
    assert size(result[1])+16 < counts.BUDGET
    json.dumps(result, allow_nan=False)


def test_joint_field_control(result):
    report, data = result
    for row in report["joint"]:
        unit = 1/108 if row["shared"] else 0
        assert counts.overlap(row["unit"], [unit]*2)
        assert reader.half(row["unit"]) < .000001
    for separate, shared in zip(data["joint"][::2], data["joint"][1::2], strict=True):
        x, y = separate["rates"], shared["rates"]
        for r, s in zip(x[:3], y[:3], strict=True):
            assert max(abs(i-j) for i, j in zip(r, s, strict=True)) < 2*counts.ERROR*counts.TRIALS
        assert np.linalg.norm(np.subtract(x[3], y[3])) > .3*counts.TRIALS
    with pytest.raises(ValueError):
        joint.phase([counts.TRIALS//2]*2)


def test_spread_commuting_control():
    x, y = frame.RIGHT[:2]
    a, b = frame.rotation(x), frame.rotation(y)
    for k in frame.GRID:
        v = locality.alternative(x, k)
        w = locality.alternative(y, k)
        assert np.allclose(v.conj().T @ v, frame.I)
        assert np.allclose(w.conj().T @ w, frame.I)
        assert np.allclose(frame.block(a @ k) @ v, v @ frame.block(k))
        assert np.allclose(frame.block(b @ k) @ w, w @ frame.block(k))
        assert np.allclose(locality.alternative(y, a @ k) @ v, locality.alternative(x, b @ k) @ w)
    assert locality.loss(counts.TRIALS-1) > locality.loss(counts.TRIALS)
    with pytest.raises(ValueError):
        locality.loss(counts.TRIALS+1)
