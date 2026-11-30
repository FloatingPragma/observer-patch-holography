"""N₄ seam service with a frozen public contrast on the 12-port cell."""
from __future__ import annotations

from functools import cache

import numpy as np
from scipy.linalg import block_diag, expm

from model.executable_model import carrier

NAME = "n4_register"
TITLE = "Mamenas-Visser law"
ROLE = "experimental"
SUMMARY = ("A recorded contrast predicts the signed seam click and the two-valued sector read repeats, "
           "while opposite endpoint records persist under seam service.")
LABELLING = carrier.CELL_SEAMS
THETA = np.pi / 5
PORT_DIMENSION = 6
CONTRAST_RANGE = (0., 2**0.5)
FIRST_SECTOR = np.diag([1., 1., 1., 0., 0., 0.])
SECTORS = (FIRST_SECTOR, np.eye(PORT_DIMENSION) - FIRST_SECTOR)
for sector in SECTORS:
    sector.setflags(write=False)

PARAMETERS = {
    "theta": {"value": "pi/5", "provenance": "designed", "quantity": "seam exposure angle in radians"},
    "register": {"value": [3, 3], "provenance": "designed",
                 "quantity": "ranks of the two orthogonal port sectors"},
    "port_frame": {"value": "unnormalized golden coordinates and their Galois conjugates",
                   "provenance": "designed", "quantity": "two oriented vector frames on the common carrier"},
    "port_charge": {"value": 0, "provenance": "designed", "quantity": "Hermitian term Q_p on every port"},
    "contrast": {"value": "square root of the published squared Hilbert–Schmidt mismatch",
                 "provenance": "calibrated", "observation": "SWAP sign means on independent endpoint preparations",
                 "quantity": "classical input held fixed during the seam event"},
    "service": {"value": "same local channel at both endpoints of the booked oriented seam",
                "provenance": "designed", "quantity": "endpoint support and handedness"},
}
RECORDS = "../../experiments/n4_register/results.json"
PROOF = "../../experiments/n4_register/README.md"
PREMISES = {
    "PR-01": {
        "status": "fails", "evidence": [RECORDS, PROOF],
        "note": "The public quotient retains each endpoint's two-sector label. Its disagreeing endpoints are fixed under every allowed seam service.",
        "counterexample": "An opposite-sector pair remains opposite with probability one for every booked contrast.",
    },
    "PR-02": {
        "status": "fulfilled", "evidence": ["candidate.py", RECORDS],
        "note": "The supplied rank-three projectors partition each six-level port, with the sector records read by the trace pairing.",
    },
    "PR-44": {
        "status": "fulfilled",
        "evidence": ["candidate.py", "../../experiments/n4_register/test_n4_register.py"],
        "note": "The two addressed ports form a declared tensor split from a disjoint reference. At each fixed public contrast the product Kraus family is complete.",
    },
}
JOINT = {}


def port_vectors():
    """Native labels on the unnormalized coordinate cell and its conjugate."""
    vectors, edges = carrier.icosahedron_from_coordinates()
    labels = carrier.isomorphism(carrier.CELL_SEAMS, edges)
    vectors = vectors[labels]
    golden = (1 + 5**0.5) / 2
    conjugate = np.where(abs(vectors) == golden, np.sign(vectors) * (1 - golden), vectors)
    return vectors, conjugate


def hat(vector):
    x, y, z = vector
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def generators(vectors, conjugate, charges=None):
    """Build D_p with a Hermitian 3-by-3 Q_p, zero for the rotation experiment."""
    if charges is None:
        charges = np.zeros((len(vectors), 3, 3))
    return [
        block_diag(hat(v / 2) + 1j * charge, hat(w / 2))
        for v, w, charge in zip(vectors, conjugate, charges, strict=True)
    ]


def seam_terms(left, right):
    return (left + right) / 2, 0.5j * (left @ right - right @ left)


@cache
def _cell_generators():
    return generators(*port_vectors())


def cell_seam_terms(edge):
    a, b = edge
    if (min(a, b), max(a, b)) not in LABELLING:
        raise ValueError(f"{edge} is not a seam of the N₄ cell")
    port_generators = _cell_generators()
    return seam_terms(port_generators[a], port_generators[b])


def seam_unitary(terms, contrast, *, commutator=True):
    gamma, delta = terms
    bracket = 1j * contrast * gamma
    if commutator:
        bracket += contrast**2 * delta
    return expm(1j * THETA * bracket)


def mismatch(left, right):
    difference = left - right
    return float(np.vdot(difference, difference).real)


def kraus(unitary, projectors=SECTORS):
    return tuple(unitary @ projector for projector in projectors)


def seam_kraus(edge, contrast, *, commutator=True):
    """The one-port Kraus family used at both ends of the ordered seam."""
    lo, hi = CONTRAST_RANGE
    if not lo <= contrast <= hi:
        raise ValueError("N₄ contrast lies outside its physical interval")
    return kraus(seam_unitary(cell_seam_terms(edge), contrast, commutator=commutator))


def channel(operators, density):
    return sum(operator @ density @ operator.conj().T for operator in operators)


def probability(density, effect):
    return float(np.trace(effect @ density).real)


def lueders(density, projector):
    """Return the branch probability and the conditional density if it exists."""
    projected = projector @ density @ projector
    weight = float(np.trace(projected).real)
    return weight, projected / weight if weight > 0 else None


def pair_kraus(operators):
    """Use the same supplied setting at the two addressed register factors."""
    return tuple(np.kron(left, right) for left in operators for right in operators)


def exchange_control(operators, joint, weight):
    """Apply the frozen channel at both ports, then swap with a shared coin."""
    if not 0 <= weight <= 1:
        raise ValueError("swap probability must lie between zero and one")
    pinched = channel(pair_kraus(operators), joint)
    swapped = pinched.reshape((PORT_DIMENSION,) * 4).transpose(1, 0, 3, 2).reshape(pinched.shape)
    return (1 - weight) * pinched + weight * swapped


def marginals(joint):
    pair = joint.reshape((PORT_DIMENSION,) * 4)
    return np.trace(pair, axis1=1, axis2=3), np.trace(pair, axis1=0, axis2=2)


def run(argv=None):
    from model.experiments.n4_register.__main__ import main

    return main(argv)
