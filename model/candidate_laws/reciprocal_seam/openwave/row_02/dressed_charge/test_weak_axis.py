"""Exact four-slot exchange, charge-controlled push and all measured branches."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.charge_echo import measure as echo
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_axis as a

f = a.f


def test_exact_star_and_two_gains():
    assert (a.H, a.TRACK, a.HOLD) == (1553752688, (3, 2, 10), 6)
    assert {tuple(sorted((6, j))) for j in a.TRACK} <= set(f.u.c.CELL)
    g = sp.Matrix(a.generator())
    eye = sp.eye(g.rows)
    z = sp.Symbol("z")
    total = sp.zeros(12)
    evolution = sp.zeros(12)
    for k in range(6):
        p = eye
        for other in range(6):
            if k != other:
                p = p@(g-other*eye)/(k-other)
        assert g@p == k*p
        total += p
        evolution += z**k*p
    assert total == eye
    s, d = (1-z**4)/4, z*(1-z**2)*(3*z**2+1)/8
    forward = d*sp.eye(3)+(s-d)*sp.ones(3)/3
    assert sp.expand(evolution.extract(a.TO, a.FROM)-forward) == sp.zeros(3)
    assert sp.expand(evolution.extract(a.FROM, a.TO)-forward) == sp.zeros(3)
    diff = s*s.subs(z, 1/z)-d*d.subs(z, 1/z)
    assert sp.factor(diff+(z-1)**4*(z+1)**4/(64*z**4)) == 0
    omega = (-1+sp.I*sp.sqrt(3))/2
    phase = sp.diag(omega**2, 1, omega)
    assert sp.expand((phase@forward)**3-s*d**2*sp.eye(3)) == sp.zeros(3)
    for gain, root, count in [(1, -omega, 1323), (.5, (sp.sqrt(3)-sp.I)/2, 507)]:
        scalar = sp.expand((s*d**2).subs(z, root))
        assert sp.expand(scalar*sp.conjugate(scalar)) == sp.Rational(count, 65536)
        for reverse in (False, True):
            np.testing.assert_allclose(a.crossing(gain, reverse), complex(scalar)*np.eye(3),
                                       atol=1e-14)
        raw = np.linalg.svd(a.crossing(gain, phase=False), compute_uv=False)
        assert raw.max()-raw.min() > .001


def test_unresolved_position_and_charge_pointer():
    # Keep both words in transit. Project the fixed reserve only.
    rng = np.random.default_rng(42)
    x = rng.normal(size=(3, 4))+1j*rng.normal(size=(3, 4))
    state = np.zeros((12, 4), complex)
    state[a.FROM] = x
    slots = a.TRACK+(a.HOLD,)
    stocks = np.array([[5 if j == l else 4 if j == u else 0 for j in slots]
                       for l, u in a.WORDS])
    step = expm(-1j*pi*a.generator()/3)
    for reserve, keep in ((5, a.TO), (4, a.FROM), (5, a.TO)):
        state = step@state
        state[stocks[:, 3] != reserve] = 0
        assert np.array_equal(np.sort(keep), np.flatnonzero(stocks[:, 3] == reserve))
        phase = np.exp(2j*pi*((stocks[:, :3] != 0)@f.t.X)/3)
        state *= phase[:, None]
    np.testing.assert_allclose(state[a.TO], a.crossing()@x, atol=1e-14)
    for j in (0, 4, 5):
        meter = np.array(echo.shift(j), int)
        for q in (f.KICK, -f.CHECK):
            pulse = np.ones(8, complex)
            pulse[5] = np.exp(1j*q)
            back = meter.T@(pulse*meter[:, 0])
            assert not back[1:].any()
            if j:
                assert abs(back[0]-np.exp(1j*a.impulse(j, True, q))) < 1e-15
                assert a.impulse(j, False, q) == q
            else:
                assert back[0] == 1


def model():
    rng = np.random.default_rng(71)
    x = (rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2)))/150
    b = (rng.normal(size=(4, 3))+1j*rng.normal(size=(4, 3)))/50000
    return x, b, f.u.frame()[1]


def test_both_interchanges_for_every_scale_sign():
    x, b, spin = model()
    p = 1323/65536
    for gain in (1., .5):
        for q in (0., f.KICK, -f.KICK, f.CHECK, -f.CHECK):
            for work, k in ((True, 0), (False, 0), (False, 1), (False, 2), (False, 3)):
                settings = (spin, .67+q, k*f.t.STEP, gain, work)
                old = f.joint(x, b, *settings)
                new = f.joint(a.crossing()@x, b@a.crossing(reverse=True), *settings)
                for (m, n, s), (u, v, t) in zip(old, new, strict=True):
                    assert abs(u/m-p) < 1e-14
                    assert abs(v/n-p*p) < 1e-14
                    np.testing.assert_allclose(s, t, atol=1e-13, rtol=0)


def test_one_slot_always_distinguishes_two_input_directions():
    x, _, _ = model()
    for basis in (np.linalg.qr(x)[0], np.fft.fft(np.eye(3))[:, :2]/sqrt(3)):
        weights = (abs(basis)**2).sum(axis=1)
        j = int(np.argmax(weights))
        assert weights[j] >= 2/3-1e-14
        plus = basis[j].conj()/sqrt(weights[j])
        minus = np.array([-plus[1].conj(), plus[0].conj()])
        distances = abs(basis@plus)**2-abs(basis@minus)**2
        assert abs(abs(distances).sum()/2-weights[j]) < 1e-14
    np.testing.assert_allclose(weights, np.full(3, 2/3), atol=1e-14)


def test_held_pole_and_fixed_track():
    gates = {tuple(p): m for p, m in a.turns()}
    assert sorted(np.linalg.matrix_rank(m) for m in gates.values()) == [1, 1, 2, 2, 3]
    x, b, spin = model()
    for p, m in gates.items():
        assert p[6] == 6
        if m.sum() == 2:
            assert tuple(np.array(p)[list(p)]) in gates
            np.testing.assert_array_equal(m@m, gates[tuple(np.array(p)[list(p)])])
        elif m.sum() == 1:
            for _, _, dist in f.joint(m@x, b, spin, .4, 0, 1, True):
                assert abs(np.array([1, 1, 1, -1])@dist@[1, -1, -1, 1]) <= 2+1e-14
    two = [m for m in gates.values() if m.sum() == 2]
    np.testing.assert_array_equal(sum(m.T@m for m in two), np.diag([1, 2, 1]))


def test_denominators_include_both_refusals():
    result = a.report(*model())
    for name in ("lower_charge", "upper_load", "upper_charge"):
        data = result[name]
        for label in ("unit", "half"):
            row = data[label]
            measurements = [row["idle"], *row["pilot"]["records"], *row["held"]["records"]]
            for setting in measurements:
                for bank in (setting["work"], *setting["positions"]):
                    count = bank["missed"]+bank["refused"]
                    for group in bank["signs"]:
                        assert sum(map(sum, group["counts"])) == group["arrivals"]
                        count += group["refused"]+group["failed"]+group["arrivals"]
                    assert count == data["trials"]
            if name == "upper_charge":
                for phase in ("pilot", "held"):
                    for key in ("work", "speed"):
                        lo, hi = row[phase][key]
                        assert lo < 0 < hi
                    assert row[phase]["inertia"] is None
    for pair in result["slots"].values():
        for row in pair:
            assert sum(row["plus"])+row["minus"]+row["refused"]+row["missed"] == f.t.TRIALS
    for row in result["turns"]:
        kept = sum(s["arrivals"]+s["failed"] for s in row["signs"])
        assert row["missed"]+row["outside"]+kept == f.STARTS
