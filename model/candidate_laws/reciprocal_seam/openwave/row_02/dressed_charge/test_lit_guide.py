"""An independent oscillator frame and a direct two-face detector replay."""

from fractions import Fraction as F
from math import exp

import numpy as np
from numpy.testing import assert_allclose as close
import pytest
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import lit_guide as g


def shifted_frame(changes, levels=11):
    """No displacements on hops. Change the oscillator origins on the three sections."""
    rows = g.profile(changes)
    energies = np.array([float(v) for _, v in rows])
    shifts = np.sign(np.arange(g.N)-33)*g.ALPHA
    hopping = np.eye(g.N, k=1)
    hopping += hopping.T
    h = (np.diag(hopping.sum(axis=1))-hopping)/2
    field = np.diag(np.arange(levels))
    create = np.diag(np.sqrt(np.arange(1, levels)), k=-1)
    h += np.diag(energies-min(energies)+g.NU*shifts**2)
    return (np.kron(h, np.eye(levels))+g.NU*(np.kron(np.eye(g.N), field)
            + np.kron(np.diag(shifts), create+create.T)))


@pytest.mark.parametrize("changes", [False, True])
def test_interlacing_and_shifted_frame(changes):
    h = shifted_frame(changes)
    direct = eigh(h, subset_by_index=[0, g.N-1], eigvals_only=True)
    lo, hi = g.bounds(changes)
    outer, inner = g.bounds(changes, 2)
    assert np.all((outer <= lo+1e-10) & (hi <= inner+1e-10))
    assert np.all((lo <= direct) & (direct <= hi))
    assert np.max(hi-lo) < 3e-10
    check = g.compare(changes)
    assert check["separation"] > 20*check["clock_radius"]
    assert check["gap_difference"] > .0015
    assert check["visibility"]["failure"] < 3e-12


def test_complement_gram_includes_both_two_hop_paths():
    h, loss, _ = g.blocks(True, 3)
    wide, _, _ = g.blocks(True, 14)
    kept = [14*j+k for j in range(g.N) for k in range(3)]
    coupling = np.delete(wide[:, kept], kept, axis=0)
    close(wide[np.ix_(kept, kept)], h, atol=1e-14)
    close(coupling.T @ coupling, loss, atol=1e-14)
    with pytest.raises(ValueError):
        g.bounds(True, gain=2)


def test_all_seeded_entrance_writes_in_the_measured_quadratures():
    light = g.light
    power = g.vacuum_acceptance(True)
    for branch in g.native_arm.launches():
        x, y = F(0), F(0)
        for move, _ in branch.steps:
            if move:
                a, b, old, new = move
                x += F((int((a, b) in light.RIM)-int((b, a) in light.RIM))*(new-old), 6)
            x, y = light.advance(x, y)
        x, y = light.advance(x, y)
        for j in range(g.N):
            if j:
                x, y = light.advance(x+(F(1, 2) if j in (33, 34) else 0), y)
            q = (x*x-light.H*x*y+y*y/light.LAMBDA)/6
            close(exp(-float(q)/light.OMEGA), power[j], atol=1e-14)
    assert min(power) > .915 and min(g.vacuum_acceptance(False)) > .939
    assert [r for r, _ in g.profile(True)[32:35]] == [-3, 0, 3]
    assert [r for r, _ in g.profile(False)[32:35]] == [-5, -2, 1]
