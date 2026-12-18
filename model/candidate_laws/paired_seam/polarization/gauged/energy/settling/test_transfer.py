"""Check the transfer by polarizing full occupied exterior words on a sphere."""

from math import sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ......reciprocal_seam_v6.geometry import load_sphere
from ....law import Law, hopping
from ...law import charges, prices
from ..law import Repair
from .transfer import block, decode
from .words import carrier


def exterior_pair(net, repair, magnitude, x, y, j, target_spin):
    # For each connection, an arbitrary superposition of these two words is
    # a determinant with one column changed. Factor the link phase out of
    # that column. The spectra of the occupied contractions are then the
    # same as at zero connection. Face characters have zero mean.
    g = load_sphere(1)
    t = hopping(g)
    n = len(net.neighbours)
    species = "colour" if j < 3 else "weak"
    b = Law().matter(t, species, np.full(n, magnitude))
    ordinary = np.vstack((np.eye(2*n), -np.eye(2*n))).astype(complex)/sqrt(2)
    extra = ordinary[:, 2*y+target_spin].copy()
    extra[2*n:] *= -1
    e = np.zeros(n)
    e[[x, y]] = prices()[charges(repair.branch)[j]]/2
    spectator = -2*magnitude*sum(g*(copies-int(name == species))
                                for name, (g, copies) in Law().blocks().items())
    sample = np.arange(4*n).reshape(2, n, 2).transpose(1, 0, 2).reshape(n, 4)
    links = net.neighbours

    def mean(a, c, electric):
        p = ordinary.copy()
        p[:, 2*x] = a*ordinary[:, 2*x]+c*extra
        bp = b @ p
        split = []
        for where in sample:
            d = p[where].conj().T @ bp[where]
            split.append((d+d.conj().T)/2)
        split = np.asarray(split)
        k = np.trace(split, axis1=1, axis2=2).real+spectator
        # The omitted contraction of the other occupied components is constant.
        exchange = np.vdot(split, split).real
        for slot in range(3):
            exchange += np.vdot(split, split[links[:, slot]]).real/3
        pair = k @ (k+k[links].mean(axis=1))-exchange
        field = k @ (electric+electric[links].mean(axis=1))
        return k.sum()+electric.sum()-repair.coupling*(pair/2+field)

    delta = mean(0, 1, e)-mean(1, 0, 0*e)
    # The anticommutator weights the off-diagonal by the mean electric word.
    t = 1/sqrt(2)
    re = (mean(t, t, e/2)-mean(t, -t, e/2))/2
    im = (mean(t, 1j*t, e/2)-mean(t, -1j*t, e/2))/2
    return np.hypot(re, im), delta


@pytest.mark.parametrize("magnitude,component,spin", [(2, 0, 1), (3, 3, 0), (3, 4, 1)])
def test_compressed_hop_and_gap(magnitude, component, spin):
    net = carrier(1)
    pair = block(net, Repair(), magnitude, 0, 16, component, spin)
    a, d = exterior_pair(net, Repair(), magnitude, 0, 16, component, spin)
    assert a == pytest.approx(pair.amplitude, abs=1e-10)
    assert d == pytest.approx(pair.gap, abs=1e-10)
    u = expm(-.025j*np.array([[0, a], [a, d]]))
    assert abs(u[1, 0])**2 == pytest.approx(pair.ideal(.025))


def test_charge_counts_and_abstention():
    assert decode([None, (0, 0, 0, 0)])["coupling"] is None
    for p in range(-6, 7):
        a = decode([None, (0, 0, 0, 0), (1, 1, -p % 13, p % 13)])
        assert a == {"coupling": p, "transfers": 1, "failed": 1, "stayed": 1}
    with pytest.raises(ValueError):
        decode([(1, 1, 2, 2)])
    with pytest.raises(ValueError):
        decode([(1, 1, -1, 1), (1, 1, -3, 3)])
