"""Check the charged paths by a second construction and exact face arithmetic."""

from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip.contact import Tip
from ..charged_ring.frames import frames
from ..matched_supply import rail
from ..port_motion import common_port, ports, release
from . import certificate, transport


def test_switch_on_every_near_branch():
    r = rail.supply(1)
    assert r.move(0, 0, 3) == 1 and r.move(1, 3, 0) == 0
    for f in (1, 3, -2, -1):
        tip = Tip(np.arange(2), 0, f, 3)
        bill = [a.cost+b.cost for a, b in zip(tip.records, r.states, strict=True)]
        assert bill[1] == bill[0]
    assert not np.any(transport.compensation())


def test_complete_swap_including_the_unused_direction():
    for z in np.exp(2j*np.pi*np.arange(20)/20):
        u = transport.contact(z)
        desired = np.kron([[0., z.conjugate()], [z, 0.]], np.eye(2))
        assert np.linalg.norm(u-desired) < 1e-12
        h = RATE*(np.eye(4)-transport.FLIP @ desired)
        # Switch-on work, switch-off recovery and the paid flip, as operators.
        gate = expm(-2j*h)
        assert np.linalg.norm(gate.conj().T @ h @ gate-h) < 1e-12
        assert np.linalg.norm(transport.FLIP @ gate-u) < 1e-12
        unpaid = transport.contact(z, paid=False)
        success, refusal = common_port.pulse(z)
        assert np.linalg.norm(unpaid[2:, :2]-success) < 1e-12
        assert np.linalg.norm(unpaid[:2, :2]-refusal[::-1]) < 1e-12
        assert np.linalg.norm(refusal) > .07
    with pytest.raises(ValueError):
        transport.contact(.98)


def test_all_half_turns_from_faces():
    assert transport.frames() == frames()
    assert certificate.check() == 360
    # Compare the sign convention with the native weak overlaps before any powering.
    a = ports.links(1)
    z = certificate.units()
    for i, j in z:
        for k in range(12):
            if (j, k) in z and (k, i) in z:
                w = z[i, j]+z[j, k]+z[k, i]
                assert abs(a[i, j]*a[j, k]*a[k, i]-np.exp(1j*np.pi*w/10)) < 1e-12
    for j in range(12):
        assert transport.facing(j)[0] == j
    with pytest.raises(ValueError):
        transport.walks(transport.IDENTITY)


@pytest.mark.parametrize("charge", [-3, -1, 0, 1, 2, 3])
def test_every_turned_input_intertwines_motion(charge):
    rng = np.random.default_rng(1409)
    links = ports.links(charge, np.exp(2j*np.pi*rng.random(12)))
    h = release.generator(int(charge > 0), links=links)
    gates = transport.turns(links)
    for frame in frames():
        for p in frame:
            assert len(list(transport.schedule(p))) == 34
            u = gates[p]
            assert np.linalg.norm(u @ u-np.eye(24)) < 1e-11
            assert np.linalg.norm(u.conj().T-u) < 1e-11
            assert np.linalg.norm(abs(u)-np.kron(np.eye(2), np.eye(12)[:, p])) < 1e-11
            v = np.kron(np.eye(3), u)
            assert np.linalg.norm(h @ v-v @ h) < 1e-11
            # Reconstruct each endpoint directly, ignoring all the undo operations.
            expected = np.zeros_like(u)
            for path in transport.walks(p):
                i, j = path[0], path[-1]
                phase = np.prod([links[y, x] for x, y in zip(path[:-1], path[1:], strict=True)])
                expected[j, i] = expected[12+j, 12+i] = phase
                expected[i, j] = expected[12+i, 12+j] = phase.conjugate()
            assert np.linalg.norm(u-expected) < 1e-11
        for p, q in permutations(frame, 2):
            a, b = gates[p], gates[q]
            assert np.linalg.norm(a @ b-(-1)**charge*b @ a) < 1e-11
    if charge == -3:
        broken = transport.turns(links, paid=False)[frame[0]]
        assert np.linalg.norm(broken @ broken-np.eye(24)) > 1
        assert np.linalg.norm(broken[12:, :12]) > 1/PHASE_DENOMINATOR
