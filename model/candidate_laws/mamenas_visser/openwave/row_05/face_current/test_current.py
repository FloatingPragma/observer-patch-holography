import itertools

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from .measure import circulation_projectors, geometry, oriented, service


def test_complete_face_sign_blocks_for_every_embedding():
    p = circulation_projectors()
    signed = p[1] - p[2]
    for face in cell().faces():
        order = oriented(face)
        for i, j in itertools.permutations(range(3), 2):
            swap = np.swapaxes(np.eye(27).reshape(3, 3, 3, 27), i, j).reshape(27, 27)
            np.testing.assert_allclose(swap @ signed @ swap, -signed, atol=1e-12)
            for sign in (1, -1):
                turn = law.seam_kraus((order[i], order[j]), 0. if sign == 1 else np.sqrt(2))[0][:3, :3]
                gate = service(np.eye(27).reshape(3, 3, 3, 27), i, j, turn, sign, 1).reshape(27, 27)
                np.testing.assert_allclose(gate.conj().T @ signed @ gate, 0, atol=1e-12)


def test_receiver_transfer_by_two_disjoint_positive_comparisons():
    # With one excitation and two possible source wires, every first negative
    # comparison localizes the incoming site and removes its relative phase.
    a, b, links = geometry()
    slots = a + b
    matrix = np.eye(6)
    for u, v in links:
        swap = np.eye(6)
        i, j = slots.index(u), slots.index(v)
        swap[[i, j]] = swap[[j, i]]
        matrix = (np.eye(6) + swap) @ matrix / 2
    cycle = np.roll(np.eye(3), 1, axis=0)
    omega = np.exp(2j*np.pi/3)
    current = (cycle - cycle.T) / (1j*np.sqrt(3))
    far = []
    for hand in (1, -1):
        launch = np.r_[omega**(-hand*np.arange(3)) / np.sqrt(3), np.zeros(3)]
        carried = (matrix @ launch)[3:]
        far.append(np.vdot(carried, current @ carried).real)
    np.testing.assert_allclose(far, [-1/12, 1/12], atol=1e-12)
