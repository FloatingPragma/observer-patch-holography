"""Check the pentagon against determinants of the original Wilson operator."""

from itertools import combinations

import numpy as np
import pytest

from ........reciprocal_seam_v6.geometry import load_sphere
from ......law import Law, hopping
from .....law import prices
from ....law import Repair
from ....order import WEAK
from ...contact import polar
from ...words import carrier
from ..preparation import compression
from .experiment import report
from .world import COUNTS, WORDS, world


def determinant(net, w, columns, angle):
    """Average over circulation with a character. Keep every spectator in this component."""
    n = len(net.neighbours)
    up = 2*np.array(w.rim.ring)
    t = hopping(load_sphere(1)).toarray()
    # The label changes by p when an occupation passes from site 4 to site 0.
    phase = np.exp(-1j*angle*w.rim.charge)
    a, b = up[0], up[-1]
    t[a:a+2, b:b+2] *= phase
    t[b:b+2, a:a+2] *= phase.conjugate()
    matter = Law().matter(t, "weak", np.full(n, 3))
    ordinary = np.vstack((np.eye(2*n), -np.eye(2*n)))/np.sqrt(2.)
    opposite = ordinary.copy()
    opposite[2*n:] *= -1
    modes = np.stack((ordinary[:, up], opposite[:, up]), axis=2).reshape(4*n, 10)
    occupied = np.column_stack((np.delete(ordinary, up, axis=1),
                                opposite[:, 2*w.rim.receiver+1], modes @ columns))
    bp = matter @ occupied
    local = []
    homes = np.arange(4*n).reshape(2, n, 2).transpose(1, 0, 2).reshape(n, 4)
    for indices in homes:
        local_term = occupied[indices].conj().T @ bp[indices]
        local.append((local_term+local_term.conj().T)/2)
    local = np.array(local)
    trace = np.trace(local, axis1=1, axis2=2).real-36*3
    exchange = np.vdot(local, local).real
    for slot in range(3):
        exchange += np.vdot(local, local[net.neighbours[:, slot]]).real/3
    pair = trace @ (trace+trace[net.neighbours].mean(axis=1))-exchange

    # Uniform circulation averages each internal link to the same price.
    flow = np.zeros_like(net.neighbours)
    for path in w.rim.paths:
        for i, j in zip(path[:-1], path[1:], strict=True):
            flow[i, tuple(net.neighbours[i]).index(j)] += 8*3
            flow[j, tuple(net.neighbours[j]).index(i)] -= 8*3
    fields = prices()[flow % 13].sum(axis=1)/2
    fields[list(w.rim.ring)] += prices().mean()-np.cos(angle)/5
    shared = trace @ (fields+fields[net.neighbours].mean(axis=1))
    return trace.sum()+fields.sum()-Repair().coupling*(pair/2+shared)


def test_coherent_character_and_four_arbitrary_orbitals():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    w = world(net, final, Repair(), spread=True)
    rng = np.random.default_rng(433)
    offsets = []
    for k in (0, 3, 10):
        angle = k*2*np.pi/13
        data = rng.standard_normal((10, 4, 2))
        columns, _ = np.linalg.qr(data[:, :, 0]+1j*data[:, :, 1])
        minors = [np.linalg.det(columns[list(s)]) for s in combinations(range(10), 4)]
        vector = np.kron(minors, np.exp(1j*angle*np.arange(13))/np.sqrt(13))
        measured = np.vdot(vector, w.generator @ vector)
        offsets.append(measured-determinant(net, w, columns, angle))
    # Only the scalar shared by the sector may be discarded.
    assert max(abs(np.subtract(offsets, offsets[0]))) < 1e-9


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_freezing_three_more_sites_recovers_the_contact(level):
    net = carrier(level)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        w = world(net, final, rule, spread=False)
        indices = np.array([np.flatnonzero(WORDS[:, [j, 4, 6, 8]].sum(1) == 4)[0]
                            for j in range(4)])
        for turn in (0, 5, -5):
            select = indices*13+turn % 13
            m = w.generator[select, :][:, select].toarray()
            phase = np.exp(-1j*np.angle(m[0, 3]))
            unit = np.diag([1., 1., phase, phase])
            actual = unit.conj().T @ m @ unit-m[0, 0]*np.eye(4)
            assert np.max(abs(actual-compression(net, final, rule, turn))) < 1e-9


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_predictions_across_spheres(level):
    net = carrier(level)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        replay = level == 4 and rule == WEAK
        result = report(net, final, rule, verbose=replay)
        if replay:
            trial = result["projected_check"]["individual"]
            assert min(trial["matched"]) > .67
            assert min(trial["single_far"]) > .73
            assert min(trial["lower"]) >= result["from_each_lower"]
            assert result["projected_check"]["uniform"]["lower"] >= result["far_lower"]
        assert result["dimension"] == 13*len(COUNTS) == 2730
        assert result["single_vacancy_lower"] > .83
        assert result["far_lower"] > .15
        assert result["from_each_lower"] > .089
        if rule.branch == "global":
            assert result["outward"] == [0]*5
            assert "single_path_far_upper_from_A" not in result
            assert result["from_each_lower"] > .53
        else:
            assert result["outward"] == [11]*5
            assert result["single_path_far_upper_from_A"] < .04
            if r == 3:
                assert result["single_vacancy_lower"] > .91
                assert result["from_each_lower"] > .33
                assert result["single_path_far_upper_from_A"] < .02
