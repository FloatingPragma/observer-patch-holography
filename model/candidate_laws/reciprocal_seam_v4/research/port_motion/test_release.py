"""Audit the lifted contacts, signed hops, detector probabilities and errors."""

from math import sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..pair_guide import source
from . import exterior, meters, ports, predict, release, replay


@pytest.mark.parametrize("side", [0, 1])
def test_full_generator(side):
    a, _ = ports.prepare(side)
    # Independent decomposition on all angular channels. Flip the central tip.
    h = release.generator(side)
    assert np.linalg.norm(h-h.conj().T) < 1e-12
    ev, cols = np.linalg.eigh(a)
    for value, v in zip(ev, cols.T, strict=True):
        m = np.array([[RATE, -RATE*value/5],
                      [-RATE*value/5, RATE+9/PHASE_DENOMINATOR]])
        k = RATE*np.eye(2)
        block = np.block([[m, k, 0*k], [k, -m, -k], [0*k, -k, m]])
        basis = np.kron(np.diag([1, 1, 1, -1, 1, 1]), v[:, None])
        assert np.linalg.norm(h @ basis-basis @ block) < 1e-12
    levels = np.linalg.eigvalsh(h)
    assert levels[23] < 0 < levels[24]
    assert .157 < levels[24] <= levels[25] < .158 < .52 < levels[26]


def test_wires_and_the_old_contact_without_branching():
    assert release.wires()["holders"] == 1190
    # Undo the five parallel paths, keeping their total gain.
    old = source.Pair()
    for side in range(2):
        a = np.eye(12, dtype=complex)
        h = release.generator(side, links=a)
        ids = np.arange(0, 72, 12)
        h = h[np.ix_(ids, ids)]
        for arm in old.arms[side]:
            b = arm.book
            target = arm.generator(0).toarray()
            # Matrix on all exterior words, with the old common scalar removed.
            signed = np.diag(b.occupied @ h.diagonal())
            for j, bits in enumerate(b.occupied):
                for x in np.flatnonzero(bits):
                    for y in np.flatnonzero(1-bits):
                        sign = (-1)**sum(bits[min(x, y)+1:max(x, y)])
                        signed[b.labels[b.words[j] ^ (1 << x) ^ (1 << y)], j] = sign*h[y, x]
            assert np.linalg.norm(signed-target) < 1e-12


def test_delay_motion_and_all_forecasts():
    report = replay.run()
    target = report["target"]
    for side, bank in enumerate(report["banks"]):
        spatial = bank["spatial"]
        assert spatial["passed"] == 144 and spatial["success"]
        assert max(abs(np.asarray(spatial["preparations"])/meters.TRIALS-1/6)) < meters.ERROR
        assert spatial["hand"][side] == 0
        assert abs(spatial["hand"][1-side]/meters.TRIALS-1/729) < meters.ERROR
        for row, test in zip(bank["rows"], target["rows"][side::2], strict=True):
            assert row["load"] == test["load"]
            assert .6 < row["emission"] < .96
            assert min(row["near"]) > 0 and max(row["near"]) <= 1
            assert replay.intersects(row["work"]["work"], test["work"])
            assert replay.intersects(row["clock"]["price"], target["price"])
            a, b = row["motion"]["price"]
            assert .12 < a < min(row["clock"]["price"]) < max(row["clock"]["price"]) < b < .20
            assert row["exchange"]["passed"] == 12
            assert all(x["resolved"] == 12 and x["matched"] for x in row["flight"])
            lo, hi = row["colour"]["per_excess"]
            assert lo < test["per_excess"] < hi and hi-lo < .10


def test_far_distributions_by_full_counting_statistics():
    pair = source.Pair()
    for side in range(2):
        p = ports.prepare(side)[1]
        v = release.channel(p)
        op = release.generator(side)
        read = np.kron(np.eye(2), v.conj()) @ expm(-1j*predict.PROBE_COUNT*op)[48:]
        b, z = release.launch(pair, 162, side)
        full = release.load_near(b, z, v)
        assert np.linalg.norm(b @ b-b) < 1e-10
        assert abs(np.trace(b)-24) < 1e-10
        cols = np.linalg.eigh(b)[1][:, -24:]
        direct = np.zeros(3)
        for x in z.T:
            if np.linalg.norm(x) < 1e-10:
                continue
            c = np.pad(np.kron(x/np.linalg.norm(x), v), (0, 48))
            assert np.linalg.norm(cols.conj().T @ c) < 1e-10
            sub = read @ np.column_stack((cols, c))
            # Product of 25 filling factors at the three cube roots of unity.
            root = np.exp(2j*np.pi/3)
            for k in range(3):
                g = np.linalg.det(np.eye(25)+(root**k-1)*sub.conj().T @ sub)
                direct += np.linalg.norm(x)**2*(g*root**(-k*np.arange(3))).real/3
        base = read @ b @ read.conj().T
        extra = read @ (full-b) @ read.conj().T
        assert np.linalg.norm(direct-exterior.distribution(base, extra)) < 1e-10
        # A determinant of the averaged full density alone invents a second added charge.
        assert np.linalg.det(extra).real > .06


def test_rates_without_any_fitted_input():
    # Middle-channel probability is monotone across the declared inversion window.
    g = RATE
    k = sqrt(2)*g
    e = np.hypot(k, np.linspace(0, 2, 200))
    assert np.all(np.diff(.5*(k*np.sin(e)/e)**2) < 0)
    with pytest.raises(ValueError, match="Unresolved kinetic"):
        meters.between(np.zeros((3, 2)), (g, g), np.random.default_rng(1283))
