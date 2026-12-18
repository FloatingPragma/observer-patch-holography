"""Check the full source operator, the calibration and detector failures."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import hadamard

from ......reciprocal_seam_v6.geometry import load_sphere
from ....law import Law, hopping
from ..law import Repair
from ..order import WEAK
from .bank import challenge, receivers
from .coherent import BASES, PRECISION, Instrument, Panel, design, read
from .contact import polar
from .neighbours import MASKS
from .phase import send
from .source import action, controls, example, probabilities, wilson
from .words import carrier


def test_operator_on_every_input():
    # Expand the *reader's* score on the Pauli basis of each setting.
    # Combine the resulting signed permutation matrices with no generator data.
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    settings = controls(net, final, Repair())
    cal = settings.standard
    values = np.concatenate((cal.base.ravel(), cal.reverse.ravel(), cal.single.ravel(),
                             settings.plus, settings.minus))
    real = Instrument.from_trains(send(v, power=PRECISION) for v in values)
    table = real.coefficients().table()
    signs = hadamard(len(MASKS), dtype=np.int8)
    coefficients = table.mean(axis=1) @ signs / (len(BASES)*len(MASKS))
    measured = np.zeros_like(signs, dtype=float)
    index = np.arange(len(MASKS))
    for axes, row in zip(BASES, coefficients, strict=True):
        rotate = int(axes @ (1 << np.arange(10)))
        for mask in np.flatnonzero(abs(row) > 1e-14):
            assert int(mask).bit_count() <= 2
            measured[index ^ (mask & rotate), index] += row[mask]*signs[mask & ~rotate]
    predicted = np.array([action(net, final, Repair(), v) for v in np.eye(len(MASKS))])
    assert abs(measured-predicted).max() < 1e-10
    assert np.array_equal(BASES.sum(axis=0), np.full(10, 8))
    assert np.array_equal(BASES.astype(int).T @ BASES, 4*(1+np.eye(10)))


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_energy_of_a_coherent_source(level):
    net = carrier(level)
    for repair, r in ((Repair(), 3), (WEAK, 2)):
        final = (polar(-1, r),)*len(net.neighbours)
        result = example(net, final, repair)
        assert result["resolved"] and result["design"]["scores_per_copy"] <= 2400
        plus, minus, even, odd = result["means"]
        assert plus["lower"]-minus["upper"] > 2*result["design"]["target"]
        assert even["lower"] > odd["upper"]
        v = np.exp(1j*np.arange(1024)**2)/32
        settings = controls(net, final, repair)
        h = settings.coefficients().table()
        bands = np.einsum("sij,sj->i", h, probabilities(v))/16
        actual = np.vdot(v, action(net, final, repair, v))
        assert abs(actual.imag) < 1e-13 and bands[0] <= actual.real <= bands[1]
        a, _ = receivers(net)
        for t, b in zip(wilson(net, a), settings.coefficients().tilt, strict=True):
            assert b.low <= .011*t <= b.high


def test_detector_control_and_count_interface():
    net = carrier(1)
    final = (polar(1, 2),)*len(net.neighbours)
    instrument = controls(net, final, WEAK)
    panel = Panel(instrument.standard)
    _, unknowns, _ = challenge(net, final, WEAK)
    for key in (0, 7, 518, 992, 1023):
        means, = panel.means(unknowns[key])
        assert panel.decode(means).tolist() == [key]
    table = instrument.coefficients().table()
    # Coarse target for a short test of parsing, with deterministic rounded counts.
    plan = design(table, panel, tolerance=8.)
    n = plan["shots_per_unknown_mean"]
    records = [(i % 16, np.rint(n*(panel.signatures[518]+1)/2).astype(int))
               for i in range(plan["unknowns"])]
    read(instrument, records, tolerance=8.)
    with pytest.raises(ValueError):
        read(instrument, records[:-1], tolerance=8.)
    with pytest.raises(ValueError):
        read(instrument, [(0, np.full(60, n+1))], tolerance=8.)
    with pytest.raises(ValueError):
        Panel(replace(instrument.standard, error=.001))
    with pytest.raises(ValueError):
        Instrument.from_trains([send(.1)])
    with pytest.raises(ValueError):
        design(table, panel, tolerance=1e-9)
    assert example(net, final, Repair(0.)) == {"resolved": False}


def test_diagonal_blindness_and_needed_pairs():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    instrument = controls(net, final, Repair())
    table = instrument.coefficients().table()
    for bit, reverse in ((1, False), (3, True)):
        plus = np.zeros(1024)
        plus[[0, bit]] = 1/np.sqrt(2.)
        minus = plus.copy()
        minus[bit] *= -1
        left, right = probabilities(plus), probabilities(minus)
        assert np.array_equal(left[0], right[0])
        if reverse:
            assert np.allclose(left @ MASKS, right @ MASKS)
        delta = np.sum(table.mean(axis=1)*(left-right))/16
        assert abs(delta) > 1e-4
        wrong = replace(instrument, minus=instrument.plus).coefficients().table()
        assert abs(np.sum(wrong.mean(axis=1)*(left-right))) < 1e-12


def test_transverse_arms_against_whole_occupied_blocks():
    # Directly project the native Wilson generators into occupied orbitals.
    # Every column has support at one home. Its two endpoint shares in
    # the exchange contraction have total weight (1+G_xy)/2.
    net = carrier(1)
    n = len(net.neighbours)
    a, _ = receivers(net)
    final = (polar(1, 3),)*n
    rule = Repair()
    settings = controls(net, final, rule)
    t = hopping(load_sphere(1))
    blocks = [Law().matter(t, block, np.full(n, 3)) for block in ("colour", "weak")]
    order = np.arange(n)
    g = np.eye(n)
    g[order[:, None], net.neighbours] = 1/3
    weight = ((1+g)/2).repeat(2, axis=0).repeat(2, axis=1)
    ordinary = np.vstack((np.eye(2*n), -np.eye(2*n))).astype(complex)/np.sqrt(2.)

    def cost(source, probe=False):
        k = np.full(n, -2.*(2*12+18))
        exchange = 0.
        for b, j in zip(blocks, (0, 1), strict=True):
            p = ordinary.copy()
            for site, spin, pair in ([(a, s, source[s]) for s in (0, 1)] if j == 0
                                     else ([(0, 0, (0., 1.))] if probe else [])):
                col = 2*site+spin
                p[col, col] = (pair[0]+pair[1])/np.sqrt(2.)
                p[col+2*n, col] = (-pair[0]+pair[1])/np.sqrt(2.)
            occupied = p.conj().T @ (b @ p)
            k += occupied.diagonal().real.reshape(n, 2).sum(axis=1)
            exchange += (abs(occupied)**2*weight).sum()
        return k.sum()-rule.coupling/2*(k @ g @ k-exchange)

    z = [1., 0.]
    for sign in (1, -1):
        basis = [z, np.array([1., sign])/np.sqrt(2.)]
        ref = settings.plus if sign == 1 else settings.minus
        # Receiver 6 differs from receiver 2 in mixing. Compare their
        # changes after dividing by the separately measured bare readings.
        shifted = .011*(cost(basis, True)-cost(basis))
        base = settings.standard.base[0]
        bare = (base+settings.standard.reverse[0])/2
        assert (base[6]-shifted)/bare[6] == pytest.approx((base[2]-ref[1])/bare[2], abs=1e-11)
    pair = ([.6, .8j], [.8, -.6])
    v = np.zeros(1024, dtype=complex)
    v[:4] = np.kron(pair[1], pair[0])
    assert np.vdot(v, action(net, final, rule, v)).real == pytest.approx(
        .011*(cost(pair)-cost([z, z])), abs=1e-11)
