"""Check the transfer with the native exterior blocks and altered clocks."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm

from .......reciprocal_seam_v6.geometry import load_sphere
from .....law import Law, hopping
from ....law import charges, prices
from ...law import Repair
from ...order import WEAK
from ..contact import polar
from ..routes import geometry
from ..words import carrier
from .experiment import compare, decode
from .forecast import CHECKS, appointments, evolve, leakage
from .preparation import compression, ledger, pentagon, standards
from .reader import read


def occupied_block(net, rule, magnitude, winding):
    # All four columns share the same exterior spectators. Work at zero
    # connection with the matching link phase absorbed into the active column.
    n = len(net.neighbours)
    path = geometry(net)[0][0]
    a, _, b = path
    t = hopping(load_sphere(1))
    matter = Law().matter(t, "weak", np.full(n, magnitude))
    ordinary = np.vstack((np.eye(2*n), -np.eye(2*n))).astype(complex)/np.sqrt(2.)
    other = ordinary.copy()
    other[2*n:] *= -1
    states = np.stack((ordinary[:, 0], other[:, 0], ordinary[:, 2*a], other[:, 2*a]), axis=1)
    ordinary[:, 2*a] = other[:, 2*b+1]
    homes = np.arange(4*n).reshape(2, n, 2).transpose(1, 0, 2).reshape(n, 4)
    q = charges(rule.branch)[3]
    fields = [prices()[ledger(net, path, pentagon(net), q, winding, k >= 2)].sum(axis=1)/2
              for k in range(4)]

    def value(v, field):
        p = ordinary.copy()
        p[:, 0] = states @ v
        bp = matter @ p
        split = []
        for where in homes:
            c = p[where].conj().T @ bp[where]
            split.append((c+c.conj().T)/2)
        split = np.asarray(split)
        k = np.trace(split, axis1=1, axis2=2).real-36*magnitude
        exchange = np.vdot(split, split).real
        for slot in range(3):
            exchange += np.vdot(split, split[net.neighbours[:, slot]]).real/3
        pair = k @ (k+k[net.neighbours].mean(axis=1))-exchange
        shared = k @ (field+field[net.neighbours].mean(axis=1))
        return k.sum()+field.sum()-rule.coupling*(pair/2+shared)

    basis = np.eye(4)
    out = np.diag([value(v, w) for v, w in zip(basis, fields, strict=True)]).astype(complex)
    out -= np.eye(4)*out[0, 0]
    for i, j in zip(*np.triu_indices(4, 1), strict=True):
        w = (fields[i]+fields[j])/2

        def delta(phase):
            d = phase*basis[j]
            return (value((basis[i]+d)/np.sqrt(2.), w)-value((basis[i]-d)/np.sqrt(2.), w))/2

        out[i, j] = delta(1.)-1j*delta(1j)
        out[j, i] = out[i, j].conjugate()
    # Do not replace each entry by its modulus. Keep the interference sign.
    unit = np.diag([1., 1., *([np.exp(-1j*np.angle(out[0, 3]))]*2)])
    return unit.conj().T @ out @ unit


@pytest.mark.parametrize("rule,magnitude,winding", [
    (Repair(), 3, 0), (WEAK, 2, 5), (Repair(), 3, -5), (Repair(branch="global"), 3, 5)])
def test_compression(rule, magnitude, winding):
    net = carrier(1)
    final = (polar(1, magnitude),)*len(net.neighbours)
    exterior = occupied_block(net, rule, magnitude, winding)
    reference = compression(net, final, rule, winding)
    assert np.max(abs(exterior-reference)) < 1e-10
    assert np.max(abs(expm(-12j*exterior)-evolve(reference, 12.))) < 1e-8


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_spectator_failures_and_orientation(level):
    net = carrier(level)
    n = len(net.neighbours)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*n
        result = compare(net, final, rule)
        first = result["one_tick"]
        direct = result["unfiltered"]
        assert first["changed"].low > 50*first["restored"].high
        assert direct["changed"].low > 5000*direct["restored"].high
        assert result["restored_lower"] > .66
        if rule.branch == "electric":
            assert max(result["arrival_upper"].values()) < .12
            assert result["trials_per_setting"] <= 27
        else:
            assert result["reverse_restored_lower"] > .94
            assert "threshold" not in result
        for turn, block in result["blocks"].items():
            exact = compression(net, final, rule, turn)
            t = .011
            for visit in appointments(result["blocks"][5]):
                u = expm(-1j*t*visit*exact)
                error = leakage(n, visit, t, CHECKS)
                if turn == 5:
                    assert (abs(u[2, 0])-error)**2 >= result["restored_lower"]
                else:
                    upper = min(1., np.linalg.norm(u[2:, :2], 2)+error)**2
                    assert upper <= result["arrival_upper"][turn]
            if turn == 0:
                u = expm(-1j*t*exact)
                assert first["changed"].low <= abs(u[3, 0])**2 <= first["changed"].high


def test_changed_ticks_and_reports():
    net = carrier(1)
    final = (polar(-1, 3),)*len(net.neighbours)
    ticks = ((.009, .013, .011), (.012, .008, .016))
    witness, report, settings = standards(net, final, Repair(), ticks=ticks)
    for winding in (0, 5, -5):
        matrix, radius = read(witness, report, settings, winding).matrices()
        assert np.linalg.norm(matrix-.009*compression(net, final, Repair(), winding), np.inf) < radius
    with pytest.raises(ValueError):
        read(witness, report, replace(settings, residue=0), 0)
    with pytest.raises(ValueError):
        read(witness, report, settings, 1)
    assert not compare(net, final, Repair(0.))["resolved"]
    with pytest.raises(ValueError):
        compare(net, final, Repair(.1))
    with pytest.raises(ValueError):
        compare(net, (polar(1, 3), *final[1:]), Repair())


def test_terminal_records():
    bins = decode([None, (1, 0, 5, 8), (2, 0, 5, 8), (0, 1, 8, 5), (0, 2, 8, 5)], 5, 3)
    assert set(bins.values()) == {1}
    with pytest.raises(ValueError):
        decode([(0, 1, 8, 5)], 5, 0)
    with pytest.raises(ValueError):
        decode([(1, 2, 5, 8)], 5, 3)
    with pytest.raises(ValueError):
        decode([], 5, 3)
