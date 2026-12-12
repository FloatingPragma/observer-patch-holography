"""Audit charge routes, frame loss and the independent current comparison."""

from math import sin, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    frame_dimers as guide, frame_turns as frame,
)


def test_all_routes_and_reverse():
    for perm in (*frame.group().dest, tuple(reversed(range(30)))):
        check = guide.transfer(perm)
        assert check == dict(dest=tuple(perm), steps=180, squares=90*(235+238))
    with pytest.raises(ValueError, match="permutation"):
        guide.transfer([0]*30)


def test_phases_of_the_local_permutation():
    # Exchange two active slots. Swapping only the middle seam twice
    # without the initial hold or idle partners would expose the route.
    for block in range(2, 60, 2):
        history = [[k] for k in range(block, block+4)]
        for rounds in ((), (0, 2), (1,), (0, 2), (1,), (0, 2)):
            for path in history:
                k = path[-1]
                for i in rounds:
                    if k == block+i:
                        k += 1
                    elif k == block+i+1:
                        k -= 1
                path.append(k)
        assert [p[-1] for p in history] == [block+2, block+3, block, block+1]
        assert all(sum(guide.catalog()[p[1:]]) == 1419 for p in history)


def test_projected_matrix_and_first_order_current():
    p = frame.projector()
    ps = np.kron(p, np.eye(2))
    link = np.array([[0, 0], [1, 0]])
    cross = np.kron(p @ guide.SHIFT @ p, link)
    delta = (guide.generator(True)-guide.generator(False))[guide.ACTIVE, guide.ACTIVE]
    np.testing.assert_allclose(ps @ delta @ ps, (ps-cross-cross.conj().T)/2, atol=1e-12)
    singular = np.linalg.svd(p @ guide.SHIFT @ p, compute_uv=False)
    assert singular[0] > .30 > .17 > singular[1] > .16
    assert guide.projected_shift() < .352**2
    for slot in (4, 16):
        for phase in (1, 1j):
            ray = p[:, slot]*sqrt(15)
            z = ray.conj() @ guide.SHIFT @ ray
            expected = (phase+phase.conjugate()*z).imag/2
            assert abs(guide.readout(slot, True, phase=phase)["current"]-expected) < 1e-12


@pytest.mark.parametrize("contrast", (False, True))
def test_worst_case_reopened_loss(contrast):
    p = frame.projector()
    # Resolve the selected four-dimensional frame and orbital space.
    basis = np.linalg.eigh(p)[1][:, -2:]
    code = np.zeros((66, 4), complex)
    code[guide.ACTIVE] = np.kron(basis, np.eye(2))
    for opened in (False, True):
        energies, modes = np.linalg.eigh(guide.generator(opened, contrast))
        out = modes @ (np.exp(-1j*energies[:, None]/3)*(modes.T @ code))
        keep = code.conj().T @ out
        if opened:
            loss = 1-np.linalg.svd(keep, compute_uv=False)[0]**2
            assert loss > guide.loss_floor() > .01489
        else:
            np.testing.assert_allclose(out, code @ keep, atol=1e-12)
            gap = sqrt(.5**2+(1/24)**2)
            for i in (4, 16):
                assert abs(guide.readout(i, False, contrast)["drift"]-sin(2*gap/3)/(4*gap)) < 1e-12


def test_independent_continuity_reading():
    # Integrate each rightward bond current directly in the energy basis.
    h = guide.generator(True)
    e, modes = np.linalg.eigh(h)
    difference = e[:, None]-e[None, :]
    factor = np.exp(1j*difference/6)*np.sinc(difference/(6*np.pi))/3
    for slot in (4, 16):
        state = np.zeros(66, complex)
        state[guide.ACTIVE] = np.kron(frame.projector()[:, slot], [1, 1j])*sqrt(15/2)
        u = modes.T @ state
        coherences = modes @ (np.outer(u.conj(), u)*factor) @ modes.T
        drift = np.imag(np.trace(coherences, offset=1))
        assert abs(drift-guide.readout(slot, True)["drift"]) < 1e-12
    assert guide.readout(16, True)["drift"]-guide.readout(4, True)["drift"] > .032
