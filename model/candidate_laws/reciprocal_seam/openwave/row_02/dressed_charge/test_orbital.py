"""Control the three-spoke reader without inferring spin from an exchange fringe."""

from fractions import Fraction as F
from math import sqrt

import numpy as np
from numpy.testing import assert_allclose as close
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital as o


@pytest.mark.parametrize("support,change", [(57, F(-1, 12)), (8, F(-1, 4))])
def test_direct_cuts_and_full_spectral_branches(support, change):
    columns, fields, costs, gates, _ = o.circuit(support)
    close(columns, [[-.5, 0, .5, 0, 0]]*2)
    assert costs[0] == F(9, 36)+(-change+F(1, 36) if support == 57 else -change)
    assert costs[1]-costs[0] == change-F(1, 12)
    assert all(c-costs[0] == change for c in costs[2:])
    # Direct orientation away from the hub, independently of the tree root.
    for position, field in zip(o.OWNERS, fields, strict=True):
        expected = [-1+3*(position in (o.A, o.DONOR)),
                    -1+3*(position == o.B), -1+3*(position == o.C)]
        assert [-field[1], field[2], field[3]] == expected
    for gain in (1, .5):
        h, spectrum, weights, _ = o.spectrum(support, gain)
        bright = np.array([[1.5*gain-1/12, -sqrt(3)*gain/2],
                           [-sqrt(3)*gain/2, gain/2]])
        lo, hi = np.linalg.eigvalsh(bright)+float(change)
        line = gain/2+float(change)
        close(spectrum, [lo, line, line, hi], atol=2e-15)
        assert lo < 0 and lo < line < hi
        close(sum(weights[1:3]), 2/3)
        p = o.sector(gates)
        close(h @ p, line*p, atol=1e-15)
        close(p @ p, p, atol=1e-15)
        assert np.linalg.matrix_rank(p) == 2


@pytest.mark.parametrize("support", [57, 8])
def test_raw_clock_and_separately_propagated_bright_terms(support):
    cols, _, costs, gates, _ = o.circuit(support)
    idle, ab, bc, ca = o.stepped(support)
    phase = np.exp(-1j*float((costs[1]+5*costs[2])/3))
    for op, perm in zip((idle, ab, bc, ca), (np.eye(5), *o.exchanges(gates)), strict=True):
        close(op[:, 2:], phase*perm[:, 2:], atol=1e-15)
        close(op[0, 0], np.exp(-2j*float(costs[0])))
    h, _, _, changes = o.spectrum(support, .5)
    line = .25+float(changes[2])
    incoming = sqrt(2)*cols[1]*np.exp(-1j*np.array(costs, float)/3)
    output = []
    for n in (0, 1, 5, 17, 100):
        psi = expm(-1j*n*h/3) @ incoming
        hands = []
        for route in (idle, ab):
            # A local projective readout on 10 and 11. No spectra as input.
            d, a = (route @ psi)[[0, 2]]
            hands.append(2*d.conjugate()*a)
        output.append(hands[1]-hands[0])
    close(abs(output[0]), 1.)
    close(output/output[0], np.exp(-1j*line*np.array([0, 1, 5, 17, 100])/3), atol=1e-13)


def test_controlled_order_and_uncontrolled_rotations():
    *_, gates, _ = o.circuit(57)
    ab, bc, ca = o.exchanges(gates)
    p = o.sector(gates)
    a, b, failed = o.turns(gates)
    close((a @ b+b @ a) @ p, 0., atol=1e-15)
    close(b.T @ b, .75*p, atol=1e-15)
    close(b.T @ b+failed.T @ failed, np.eye(5))
    # No physical pair of distinct terminal flips anticommutes on this sector.
    close((ab @ bc+bc @ ab) @ p, -p, atol=1e-15)
    close(np.linalg.matrix_power(ab @ bc, 3), np.eye(5))
    close(o.triangle(gates), [-1/8, 1/64])
    for incident in (np.array([0, 0, 2, -1, -1])/sqrt(6),
                     np.array([0, 0, 0, 1j, -1j])/sqrt(2)):
        probabilities = o.polarimeter(gates, incident)
        close([sum(v) for v in probabilities.values()], [0, .75, .25, 0], atol=1e-15)
        assert all(np.all(v[:2] == 0) for v in probabilities.values())
    # Replacing the lower by an upper on vacancies carries zero charge.
    # The terminal permutations are unchanged, with all electric phases common.
    unit = np.eye(5)
    actions = [unit[:, indices] for indices in
               ([0, 1, 3, 2, 4], [0, 1, 2, 4, 3], [0, 1, 4, 3, 2])]
    close(actions, [ab, bc, ca])
    with pytest.raises(ValueError):
        o.polarimeter(gates, np.zeros(5))


def test_moving_a_colour_breaks_isolation_and_resolves_all_four_lines():
    h, values, weights, changes = o.spectrum(57, 1, displaced=True)
    assert changes == [0, 0, F(-1, 12), F(1, 4), F(1, 12)]
    close(values, [0.03608822, .5, .68896340, 2.02494839], atol=1e-8)
    assert min(weights) > .035 and np.min(np.diff(values)) > .18
    odd = np.array([0, 0, 1, -1, 0])/sqrt(2)
    assert abs((h @ h @ odd)[1]) > .11
    with pytest.raises(ValueError):
        o.aperture(8, displaced=True)


def test_simulated_counts_and_unmatched_route_control():
    report = o.run()
    for data in report["records"]:
        lo, hi = data["interval"]
        assert lo < F(data["line"]) < hi and hi-lo < 3.4e-6
    matched, unbalanced = report["stepped"]
    assert matched["accept_plus"] < 1e-25
    assert 8e-5 < unbalanced["accept_plus"] < 1e-4
    rng = np.random.default_rng(16)
    data = o.count(57, 1, rng)
    with pytest.raises(ValueError, match="Incomplete"):
        o.decode(data[:-1])
    with pytest.raises(ValueError, match="inconsistent"):
        o.decode(np.broadcast_to(data[:, :1], data.shape))
    data[-1] = data[-1, ::-1].copy()
    with pytest.raises(ValueError, match="successive"):
        o.decode(data)
