"""Check both turn orders by following the actual link writes on a random field."""

import numpy as np
import pytest
from scipy.sparse import eye
from scipy.sparse.linalg import spsolve

from . import bath, turns
from ..pair_source import loops, pulse


def integral(e, p, b):
    """Integrate the resolvent directly, with an independent face solve."""
    k = (b.T @ b).tocsc()
    v = b.T @ e
    nodes, weights = np.polynomial.legendre.leggauss(10)
    total = 0.
    for x, w in zip(nodes, weights, strict=True):
        t = (1-x*x)/4
        inverse = spsolve(eye(len(p), format="csc")-t*k, np.column_stack((v, p)))
        total += w*(e @ e+t*(v @ inverse[:, 0])+(p-v) @ inverse[:, 1])/2
    return bath.CHI*total


@pytest.fixture(scope="module")
def bank():
    chart, _, _ = loops.geometry()
    return chart, *pulse.faces(chart)


@pytest.mark.parametrize("side", [0, 1])
def test_winding_and_pulse(bank, side):
    chart, curl, area = bank
    row, data = turns.trial(chart, curl, area, side)
    e, angle, e1, p1, e2, p2, b = data
    assert row["sizes"] == [6, 6]
    assert abs(row["commutator"]-np.pi) < 1e-10
    for name, de, dp in (("first", e1, p1), ("second", e2, p2)):
        estimate, tail = row[name]
        assert tail < 1e-13
        assert abs(estimate-integral(de, dp, b)) < 1e-10
    rng = np.random.default_rng(77+side)
    blank = rng.normal(size=len(e1))
    # No matter or phase reading is made between the two operations.
    for start in row["home"]:
        for strength, expected in ((0, 1.), (.5, .5), (1, 0.)):
            amplitudes = []
            for order in ((0, 1), (1, 0)):
                pos = start
                field = blank.copy()
                phase = 1.
                for k in order:
                    route = turns.circuit(chart, row["faces"][k], row["home"],
                                          bath.LINKS[1-side])
                    for _ in route:
                        nxt = route[pos]
                        i = chart.index[tuple(sorted((pos, nxt)))]
                        field[i] += bath.J*(1-2*side)*(1 if pos < nxt else -1)
                        pos = nxt
                    if k == 1:
                        phase *= np.exp(1j*strength*angle*field[e])
                assert pos == start
                np.testing.assert_allclose(field-e2-e1, blank, atol=1e-14)
                amplitudes.append(phase)
            assert abs(abs(sum(amplitudes)/2)**2-expected) < 1e-13
    # The same two quadrature changes can be booked without any mobile charge.
    assert abs(np.exp(1j*angle*e1[e])+1) < 1e-14
    assert abs(turns.symplectic(e1, p1, 0*e2, p2, b)-np.pi) < 1e-10
    assert row["first"][0]+row["phase_only"][0] > np.pi/20


def test_a_carried_doublet_and_a_spectator_are_tied():
    rng = np.random.default_rng(1197)
    for _ in range(5):
        u, _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
        frame, swap, (a, b) = turns.doublet(u)
        np.testing.assert_allclose(swap[2:, :2], u, atol=1e-14)
        np.testing.assert_allclose(swap @ swap, np.eye(4), atol=1e-14)
        np.testing.assert_allclose(a @ b + b @ a, 0, atol=1e-14)
        # Truncate arbitrarily at three field coordinates. The two measured
        # location blocks can be different and need not commute.
        field = [rng.normal(size=(3, 3)) for _ in range(2)]
        diagonal = sum(np.kron(np.diag(np.repeat(np.eye(2)[i], 2)), f+f.T)
                       for i, f in enumerate(field))
        charge = diagonal + bath.G*np.kron(np.eye(4)-swap, np.eye(3))
        stored = diagonal + bath.G*np.kron(np.eye(2)-np.eye(2)[::-1], np.eye(6))
        g = np.kron(frame, np.eye(3))
        np.testing.assert_allclose(g @ stored @ g.conj().T, charge, atol=1e-14)
        for turn in (a, b):
            gate = np.kron(turn, np.eye(3))
            np.testing.assert_allclose(gate @ charge, charge @ gate, atol=1e-14)
    with pytest.raises(ValueError):
        turns.doublet(np.ones((2, 2)))
