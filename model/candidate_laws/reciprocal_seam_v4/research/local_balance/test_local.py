"""Compare the returned prices to direct propagation, and test which alternatives survive."""

import json
from itertools import combinations
from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ..turning_scale import frame as f
from ..two_lane import counts
from . import current, path, portal, resolve
from .__main__ import replay


@pytest.fixture(scope="module")
def result():
    return replay()


def test_four_inverse_readings(result):
    report, _ = result
    expected = pi/8*np.sqrt([1, 3, 5, 7, 11, 13, 17, 19, 27, 37])
    assert len(report["local"]) == 4
    for local, other in zip(report["local"], report["directed"], strict=True):
        for price, (lo, hi) in zip(expected, local["intervals"], strict=True):
            assert lo < price < hi
        a = local["intervals"][0]
        assert a[0] > .392690 and a[1] < .392708
        assert counts.overlap(a, other["price"])
        assert other["price"][0] > .39265 and other["price"][1] < .39275
        assert other["admitted"][0] > .78866


def test_spatial_control_and_local_ambiguity(result):
    out, _ = result
    assert sum(x["misses"] for x in out["original_steps"]) == 0
    assert sum(x["misses"] for x in out["altered_steps"]) == 352
    assert max(x["worst"] for x in out["original_steps"]) < .00004
    assert max(x["allowance"] for x in out["original_steps"]) < .00056
    assert min(x["admitted"][0] for x in out["original_steps"]) > .66387
    assert np.array_equal(portal.SHEAR @ portal.SHEAR % 4, np.eye(3))
    for u in f.turns():
        a = f.rotation(u)
        assert np.all((a @ portal.SHEAR-portal.SHEAR @ a) % 4 == 0)
    full = portal.background()
    left, right = portal.Receiver(full), portal.Receiver(full, True)
    for port in portal.PORTS:
        assert np.allclose(list(left.returns(*port, 384)), list(right.returns(*port, 384)),
                           atol=1e-12, rtol=0)


def test_local_input_is_a_packet():
    app = portal.Receiver(portal.background())
    for port in portal.PORTS:
        _, v, p = app.release(*port)
        a = v.reshape(64, 4)/sqrt(p)
        y = np.einsum("kij,kj->ki", app.h, a)
        price = abs(np.vdot(a, y))
        assert 1.3143 < price < 1.3145
        assert np.vdot(y, y).real-price**2 > .18
        for t, lo, hi in [(0, .9261, .9262), (7, .00011, .00012)]:
            _, b, d = app.positions(*port, t)
            assert lo < 4*abs(d[0]-b[0]) < hi
            assert np.isclose(4*sum(abs(d-b)), 1.)


def test_withdrawal_order_on_a_nonstationary_single():
    v = np.tile(f.port(1), 64)/8
    z = np.zeros_like(v)
    z[:4] = f.port(1)
    z += 1j*v
    z /= np.linalg.norm(z)
    app = portal.Receiver(np.outer(z, z.conj()))
    # Bypass evolves z. The transferred branch leaves the guide empty,
    # then puts the stock back at the original address.
    bypass = block_diag(*app.step) @ z
    returned = np.vdot(v, z)*v
    actual = list(app.returns(1, 0, 2))[1][1]
    assert abs(actual-np.vdot(bypass, returned)) < 1e-14
    wrong = np.vdot(v, block_diag(*app.step).conj().T @ z)*np.vdot(z, v)
    assert abs(actual-wrong) > .01


def test_reject_alias_and_missing_support():
    with pytest.raises(ValueError):
        resolve.solve([[0]*4]*384)
    with pytest.raises(ValueError):
        resolve.moments([[0]*4])
    with pytest.raises(ValueError):
        resolve.isolate((1., .03), (1., .01))
    with pytest.raises(ValueError):
        resolve.isolate((1., 1e-5), (1., .01))
    with pytest.raises(ValueError):
        resolve.branch(.8j, .01)
    # Eleven well separated lines need a larger support than this apparatus allows.
    hits = []
    for t in range(384):
        z = np.mean(np.exp(-1j*np.arange(1, 12)*.2*t))
        hits.append([round(counts.TRIALS*(1+s*u)/2) for u in (z.real, z.imag) for s in (1, -1)])
    with pytest.raises(ValueError, match="Incompatible"):
        resolve.solve(hits)


def test_count_budget(result):
    def size(z):
        if isinstance(z, list):
            return sum(size(i) for i in z)
        if isinstance(z, dict):
            return sum(size(i) for i in z.values())
        return 1
    assert size(result[1]) < counts.BUDGET
    json.dumps(result, allow_nan=False)


def many(h, words):
    """Independent word generator with the graded sign on every crossing."""
    a = np.zeros((len(words), len(words)), complex)
    for k, word in enumerate(words):
        for j in word:
            a[k, k] += h[j, j]
            for i in range(len(h)):
                if i not in word:
                    new = tuple(sorted((set(word)-{j}) | {i}))
                    between = sum(min(i, j) < n < max(i, j) for n in word)
                    a[words.index(new), k] += (-1)**between*h[i, j]
    return a


def test_launch_in_all_active_occupation_words(result):
    for bank, line in portal.PORTS:
        words = list(combinations(range(8), 5-2*bank))
        h = f.block(current.directed(bank))
        free = many(block_diag(f.block((0, 0, 0)), h), words)
        j = many(block_diag(0*f.I, f.G*f.B), words)
        negative = np.linalg.eigh(h)[1][:, :2]
        base = np.trace(negative.conj().T @ (f.G*f.B) @ negative).real
        v = f.port(bank, line)
        active = [f.port(1, 1-line)]
        if not bank:
            active.extend((f.port(1, line), v))
        prep = block_diag(np.column_stack(active), negative)
        x = np.array([np.linalg.det(prep[list(q)]) for q in words])
        a, b = np.r_[v, np.zeros(4)], np.r_[np.zeros(4), v]
        contact = many(2*f.G*np.outer(a-b, (a-b).conj()), words)
        y = expm(-2j*contact) @ x
        flag = many(np.outer(a, a.conj()), words)
        if not bank:
            flag = np.eye(len(words))-flag
        win = flag @ y
        probability = np.linalg.norm(win)**2
        z = expm(-3j*free) @ win/sqrt(probability)
        velocity = np.vdot(z, j @ z).real-base
        work = np.vdot(y, free @ y).real-np.vdot(x, free @ x).real
        reading = result[0]["directed"][2*bank+line]
        assert abs(velocity-f.G/sqrt(3)) < 1e-12
        assert abs(probability-(1+1/sqrt(3))/2) < 1e-12
        assert abs(work-reading["work"]) < 1e-12
        assert np.linalg.norm(free @ z-z*np.vdot(z, free @ z)) < 1e-12
        assert abs(reading["failed"]-f.G*(1+sqrt(3))) < 1e-12
        assert all(abs(q[1]-velocity) < 1e-12 for q in reading["readings"])
        assert abs(reading["readings"][1][0]-velocity) > .09


def test_battery_and_phase_controls(result):
    pilot = result[0]["supply"]
    assert pilot["unfiltered"]["delivered"] < .42
    assert abs(pilot["unfiltered"]["switch"]) > .08
    assert pilot["forward"][-1]["residue"] > .11
    for port in portal.PORTS:
        h, k = path.instrument(*port)
        assert np.linalg.norm(h @ k-k @ h) < 1e-12
        assert np.linalg.eigvalsh(k).min() > -1e-13
        test = path.attempt(*port)
        for t in test:
            expected = ((1-1/sqrt(3))/2)**t["pulses"]
            assert abs(t["residue"]-expected) < max(1e-21, 1e-8*expected)
            assert abs(t["switch"]) < 1e-12
        assert abs(test[0]["paid"]-2*f.G/sqrt(3)) < 1e-12
        assert abs(test[-1]["paid"]-(sqrt(3)-1)*f.G) < 1e-12
        assert test[-1]["residue"] < 6e-19
