"""Check the supplied connector as a closed energy comparison and test both references."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from ..two_lane import counts, guide, reader
from . import battery as b
from . import frame, meter


def test_independent_store_and_native_control():
    assert b.TAG.words == ((2, 1, 1), (1, 2, 1), (1, 1, 2))
    basis = np.stack(b.MODES)
    assert np.allclose(basis @ basis.T, np.eye(3))
    assert np.allclose(basis @ b.PATH @ basis.T, frame.G*np.diag([0, 1, 3]))
    for mode in b.MODES[1:]:
        assert abs(np.vdot(mode, b.TAG.evolve(2, mode)))**2 < .82


def test_exactly_which_transitions_return_the_switch():
    for c in meter.CASES:
        for i in range(2):
            h, k, x, y = b.operators(c, i)
            norm = np.linalg.norm(h @ k-k @ h)
            u = expm(-2j*(h+k))
            if i == int(c == "pair"):
                assert norm < 1e-12
                assert abs(np.vdot(y, u @ x)) > 1-1e-12
                assert abs(np.vdot(x, u @ u @ x)) > 1-1e-12
            else:
                assert norm > .4
                assert abs(np.vdot(y, u @ x))**2 < .94
            high, low = [np.vdot(a, h @ a).real for a in (x, y)]
            z = u @ x
            assert np.isclose(np.vdot(x, k @ x)-np.vdot(z, k @ z),
                              abs(np.vdot(y, z))**2*(low-high), atol=1e-13)


def test_promotion_preserves_every_turn():
    a, d = b.blank(), b.promoted()
    assert abs(np.vdot(d, d)-1) < 1e-14 and abs(np.vdot(d, a)) < 1e-14
    for u in frame.turns():
        op = b.WEDGE.T @ np.kron(u, u) @ b.WEDGE
        assert np.linalg.norm(op @ d-d) < 1e-12
        assert np.linalg.norm(op @ a-a) < 1e-12
    h = b.two(frame.block(meter.REST))
    assert np.linalg.norm(h @ a-12*frame.G*a) < 1e-12
    assert np.linalg.norm(h @ d-14*frame.G*d) < 1e-12


def test_holes_and_rejected_inputs():
    def block(p):
        a = np.column_stack([frame.port(k, j) for k in (0, 1) for j in (0, 1)])
        return [guide.apply(np.diag(p), a)]
    assert np.isclose(b.acceptance(block([.1, .2, .3, .4]), "pair"), .9*.8*.3*.4)
    for c in meter.CASES:
        rho = block([1, 1, 0, 0])
        assert abs(b.acceptance(rho, c)) < 1e-14
    # Correlation between duplicate line measurements spoils a product estimate.
    v = (frame.port(1, 0)+frame.port(1, 1))/sqrt(2)
    assert abs(b.acceptance([np.outer(v, v.conj())], "pair")) < 1e-14


def test_closed_source_records(turning_report):
    report, _ = turning_report
    for case in meter.CASES:
        bank = report["battery"][case]
        assigned = report["prices"][case]["bills"]
        regular = bank["matched"]
        swap = bank["swapped"]
        for key in ("fraction", "reset"):
            assert regular[key][0] > .99999
        assert counts.overlap(regular["price"], regular["drop"], assigned[0]["lag"])
        assert counts.overlap([0, 0], regular["switching"])
        assert counts.overlap(swap["price"], assigned[0]["lag"])
        assert not counts.overlap([0, 0], swap["switching"])
        assert swap["fraction"][1] < .94
        assert not counts.overlap(counts.ratio(swap["drop"], swap["fraction"]), assigned[0]["lag"])
        assert counts.overlap(bank["tail"]["price"], assigned[1]["lag"])
        fee = (2 if case == "pair" else 1)/108
        assert counts.overlap(bank["fee"]["price"], reader.plus(assigned[0]["lag"], [fee]*2))
        assert not counts.overlap(bank["fee"]["price"], regular["price"])
    for i, rows in enumerate(report["angular"]):
        failures = []
        for r in rows:
            a, d = r["axes"]
            expected = [0, .5, .5, 0] if a == d else [.25]*4
            if any(not counts.overlap(counts.bounds(j), [p, p])
                   for j, p in zip(r["hits"], expected, strict=True)):
                failures.append([a, d])
        assert failures == ([[1, 1], [2, 2]] if i else [])
