"""Compare the returned prices to direct propagation, and test which alternatives survive."""

import json
from itertools import combinations
from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ..turning_scale import frame as f
from ..two_lane import counts, guide
from . import current, handoff, impulse, path, portal, resolve, stores, windows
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


def test_positive_windows_without_a_rank_bound(result):
    for r in result[0]["windows"]:
        a, b = r["near"]
        assert .01417 < a < 1/64 < b < .01566
        assert 0 < r["below_035"] < .000061
    with pytest.raises(ValueError):
        windows.measure([[0]*4]*383)
    # More than ten lines, including a weak lower one and one at the arc edge.
    angles = np.r_[.34999, .39270, np.linspace(.7, 2.8, 41)]
    weights = np.r_[.001, .02, np.full(41, .5/41)]
    z = np.exp(-1j*np.outer(np.arange(384), angles)) @ weights
    hits = [[round(counts.TRIALS*(1+sum(weights)+s*2*x)/4)
             for x in (v.real, v.imag) for s in (1, -1)] for v in z]
    r = windows.measure(hits)
    assert r["near"][0] < .02 < r["near"][1]
    assert .001 < r["below_035"] < .003


def test_retained_launch_and_local_recovery(result):
    report, raw = result
    assert len(report["stores"]["trials"]) == 12
    for item in report["stores"]["trials"]:
        bank = item["bank"]
        price = report["local"][2*bank+item["line"]]["intervals"][0]
        assert item["outcomes"][0][0] > .99994
        assert item["perpendicular"][1] < .000006 and item["blank"][1] < .000006
        assert counts.overlap(item["accepted"], item["per_launch"], price)
        assert .39260 < item["accepted"][0] < item["accepted"][1] < .39278
        assert counts.overlap(item["residual"], (0, 0))
        assert item["left"]["switch"][0] > .0000024
        assert item["right"]["switch"][0] > .000002
        recovered = item["recovered"]
        charge = (-1)**bank*f.Q
        assert counts.overlap(recovered["delivered"], (charge, charge))
        assert len(recovered["faces"]) == 20
        for face, limits in zip(guide.triangles(), recovered["faces"], strict=True):
            assert 2*limits[0]-1 < guide.loop(face, f.Q).real < 2*limits[1]-1
            assert guide.loop(face, 1).real < 2*limits[0]-1
    for row in report["stores"]["phase"]:
        assert row["coherent"][0] > .99994
        assert .4999 < row["copied"][0] < row["copied"][1] < .5001
    with pytest.raises(ValueError):
        stores.joint(raw["stores"]["trials"][0]["joint"][:3])


def test_pushes_and_neutral_speed(result):
    report, raw = result
    assert len(report["pushes"]) == 8
    for r in report["pushes"]:
        i = 2*r["bank"]+r["line"]
        cost = report["stores"]["trials"][3*i]["accepted"]
        clock = report["local"][i]["intervals"][0]
        matched = r["setting"] == "matched"
        assert r["misses"] == [0, 20 if matched else 19]
        assert r["speed"][0] < f.G < r["speed"][1]
        assert len(r["axes"]) == 3
        for axis in r["axes"]:
            assert counts.overlap(axis["price"], clock, cost)
            assert counts.overlap(axis["equivalent"], cost) == matched
            a, b = axis["inertia"]
            assert a < 1/(f.G*(1 if matched else .75)**2) < b
            lo, hi = axis["equivalent"]
            if matched:
                assert 2.544 < a < b < 2.549 and .39233 < lo < hi < .39307
            else:
                assert 4.519 < a < b < 4.535 and .69688 < lo < hi < .69937
    with pytest.raises(ValueError):
        impulse.read(dict(raw["pushes"][0], admitted=0))
    with pytest.raises(ValueError):
        impulse.energy((.1, .2), (.5, .6), 1)


def test_current_from_oriented_link_derivative():
    # Differentiate the generator of the real-space shifts on the periodic guide.
    h = .00001
    for axis in range(3):
        a = f.AXES[axis]
        v = (f.B-1j*a)/2
        def link(b):
            return f.B-np.exp(-1j*b)*v-np.exp(1j*b)*v.conj().T
        for b in impulse.ANGLES:
            diff = (link(b+h)-link(b-h))/(2*h)
            expected = np.sin(b)*f.B+np.cos(b)*a
            assert np.linalg.norm(diff-expected) < 1e-9
            u = impulse.push(b*np.eye(3)[axis], 2, 1.)
            assert np.linalg.norm(u-expm(-2j*f.G*(impulse.M+link(b)))) < 1e-12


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
