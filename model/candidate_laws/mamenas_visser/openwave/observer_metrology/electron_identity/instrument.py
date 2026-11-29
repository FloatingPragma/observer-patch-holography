"""Two local qutrit detections conditional on complete, independently booked seam histories."""

from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest

LABELS = ("archive_product", "odd", "even", "dephased", "orthogonal", "same")
ARMS = ("idle", "common", "cross", "pinch", "routed")
PAIRS = {"AB": (0, 1), "BC": (1, 2), "CD": (2, 3)}
TRIPLES = tuple(product((0, 1), repeat=3))  # one means a negative SWAP result
ID = np.eye(3)
SWAP = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)


def ray(state):
    return np.outer(state, state.conj())


def stock(row, ports):
    returned, active = [], []
    for p in ports:
        unitary, events = rest.material(sphere.steps(row), p, 0, np.sqrt(2))
        if np.max(abs(unitary.imag)) > 1e-12:
            raise ArithmeticError("The primary archive expects real triplet returns")
        returned.append(unitary.real[:, 0])
        active.append(len(events))
    z = returned[0]
    axis = ID[np.argmin(abs(z))]
    x = axis - (axis @ z) * z
    x /= np.linalg.norm(x)
    frame = np.column_stack((x, np.cross(z, x), z))
    np.testing.assert_allclose(frame.T @ frame, ID, atol=1e-12)
    return returned, frame, active


def common_bases(frame):
    j = np.arange(3)[:, None]
    n = np.arange(3)[None, :]
    omega = np.exp(2j * np.pi / 3)
    return [frame] + [
        frame @ (omega ** (m * j**2 + j * n) / np.sqrt(3)) for m in range(3)
    ]


def preparation(label, returned, frame):
    """Represent a correlated AB pair and independent C and D as density operators."""
    if label == "archive_product":
        a, b, c, d = returned
        return ray(np.kron(a, b)), ray(c), ray(d)
    x, _, z = frame.T
    xz, zx = np.kron(x, z), np.kron(z, x)
    pair = {
        "odd": ray((xz - zx) / np.sqrt(2)),
        "even": ray((xz + zx) / np.sqrt(2)),
        "dephased": (ray(xz) + ray(zx)) / 2,
        "orthogonal": ray(xz),
        "same": ray(np.kron(z, z)),
    }[label]
    return pair, ray(z), ray(z)


def marginals(material):
    pair, c, d = material
    t = pair.reshape(3, 3, 3, 3)
    return np.trace(t, axis1=1, axis2=3), np.trace(t, axis1=0, axis2=2), c, d


def pair_at(material, ports):
    if ports == (0, 1):
        return material[0]
    if ports == (1, 0):
        return SWAP @ material[0] @ SWAP
    local = marginals(material)
    return np.kron(local[ports[0]], local[ports[1]])


def sign_law(a, b):
    def minus(x, y):
        return float(np.clip((1 - np.trace(x @ y).real) / 2, 0, 1))

    p = np.array([minus(a, a), minus(b, b), minus(a, b)])
    return np.array([np.prod(np.where(flags, p, 1 - p)) for flags in TRIPLES])


def fired(flags):
    aa, bb, ab = (1 - 2 * bit for bit in flags)
    return bool(np.clip(aa + bb - 2 * ab, 0, 2))


FIRES = np.array([fired(t) for t in TRIPLES])


def rotate(material, turn, step):
    pair, c, d = material
    op = np.kron(turn if step == 0 else ID, turn)
    return op @ pair @ op.conj().T, (turn @ c @ turn.conj().T if step == 1 else c), d


def turns(ports):
    edges = [tuple(sorted(ports[i:i+2])) for i in (0, 1)]
    return edges, [law.seam_kraus(e, np.sqrt(2))[0][:3, :3] for e in edges]


def branches(source, gates, arm):
    """Group sign histories only when they deliver exactly the same material."""
    steps = {"idle": 0, "common": 1, "cross": 2, "pinch": 2, "routed": 2}[arm]
    current = [(np.array(1.0), source)]
    for step in range(steps):
        next_branches = []
        for weight, material in current:
            local = marginals(material)
            signs = sign_law(local[step], local[step + 1])
            for act in (False, True):
                w = np.multiply.outer(weight, signs * (FIRES == act))
                if w.sum() > 0:
                    out = rotate(material, gates[step], step) if act and arm != "pinch" else material
                    next_branches.append((w, out))
        current = next_branches
    return current


def tables(branch_bank, bases, arm):
    result = {}
    for pair, indices in PAIRS.items():
        if arm == "routed":
            indices = tuple((2, 3, 0, 1)[i] for i in indices)
        hist = []
        for basis in bases:
            measurement = np.kron(basis, basis)
            p = 0
            for weight, material in branch_bank:
                rho = pair_at(material, indices)
                diagonal = np.diag(measurement.conj().T @ rho @ measurement).real
                p = p + np.multiply.outer(weight, diagonal.reshape(3, 3))
            if np.min(p) < -1e-11 or abs(p.sum() - 1) > 1e-11:
                raise ArithmeticError("Some bookings or terminal outcomes are missing")
            hist.append(p)
        result[pair] = hist
    return result
