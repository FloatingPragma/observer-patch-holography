"""Native two-stock transfer, the common charged-family mixer and local position receivers."""

from functools import cache
from itertools import product
import math

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_formation.reference import operators

EDGES = ((0, 1), (5, 9))
SIGNS = (1, -1)
X = np.array([[0, 1], [1, 0]], complex)
IDENTITY = np.eye(2, dtype=complex)
SHIFT = tuple((IDENTITY + s * X) / 2 for s in SIGNS)


@cache
def carry(edge, sign, moved):
    """Map a full sector-zero input to its occupied output after both endpoint reads."""
    blank = np.eye(6, dtype=complex)[3]
    kraus = operators(*edge, int(sign < 0))
    blank_out = kraus[1] @ blank
    handoff = np.empty((3, 3), complex)
    for j, basis in enumerate(np.eye(6)[:3]):
        incoming = np.outer(basis, blank)
        joint = (incoming + sign * incoming.T) / 2
        if moved:
            branch = kraus[1] @ joint @ kraus[0].T
            occupied = branch.T @ blank_out.conj()
        else:
            branch = kraus[0] @ joint @ kraus[1].T
            occupied = branch @ blank_out.conj()
        handoff[:, j] = occupied[:3]
    v, w = mv.port_vectors()[0][list(edge)]
    s = math.sqrt(2) if sign < 0 else 0
    angle = -mv.THETA * (s * (v + w) / 4 + s * s * np.cross(v, w) / 8)
    receiver = Rotation.from_rotvec(angle).as_matrix()
    return receiver.T @ handoff


@cache
def paths():
    rows = {}
    for i, j, a, b in product(SIGNS, SIGNS, (False, True), (False, True)):
        m = np.kron(carry(EDGES[0], i, a), carry(EDGES[1], j, b))
        factor = (i if a else 1) * (j if b else 1) / 4
        if np.linalg.norm(m - factor * np.eye(9)) > 3e-13:
            raise ArithmeticError(
                "Occupied stocks did not preserve the whole material input"
            )
        rows[(i, j, a, b)] = (factor * factor, m)
    return rows


def build(amp, service, mode):
    """A single tag-times-angular interaction acts on every received stock."""
    if mode == "permuted_selector":
        amp = amp[[0, 2, 1]]
    projector = np.outer(amp, amp.conj())
    unit = np.eye(3)
    if mode == "common_turn":
        projector = unit
    if mode == "zero_turn":
        service = unit
    return np.kron(projector, service) + np.kron(unit - projector, unit)


def circular_basis(service):
    axis = Rotation.from_matrix(service).as_rotvec()
    _, frame = np.linalg.eigh(1j * mv.hat(axis / np.linalg.norm(axis)))
    return frame[:, [2, 0]]


def material_flight(mixer, rails, incoming, parked, observed):
    """Feed both arrived registers into one detector. The apparatus receives no tag name."""
    embed = np.kron(np.eye(3), rails)
    rail_mixer = embed.conj().T @ mixer @ embed
    unit = np.eye(3)
    projections = [np.kron(np.outer(j, j), IDENTITY) for j in unit]
    matched = sum(p @ rail_mixer @ p for p in projections)
    v = embed.conj().T @ incoming
    loss = float(
        sum(
            np.linalg.norm(p @ rail_mixer @ t @ v) ** 2
            for i, p in enumerate(projections)
            for k, t in enumerate(projections)
            if i != k
        )
    )
    # For these definite-tag releases the matched norm is the same for both circular
    # rails at every tick. Keeping the small failure probability avoids subtraction.
    refused = -math.expm1(4 * math.log1p(-loss))
    coin = matched / math.sqrt(1 - loss)
    measured = flight(coin, v, parked, observed)
    if abs(sum(measured.values()) - 1) > 3e-12:
        raise ArithmeticError("Supposed four-tick conditional flight has nonunit norm")
    return measured, refused


def flight(coin, spin, parked=False, observed=False):
    """Propagate two complete pairs from one physical site, with optional signed records."""
    if parked:
        return {"held": 1.0}
    shifts = [np.kron(np.eye(len(spin) // 2), p) for p in SHIFT]
    branches = {}
    for i, first in enumerate(SIGNS):
        for j, second in enumerate(SIGNS):
            branch = coin @ shifts[j] @ coin @ coin @ shifts[i] @ coin @ spin
            branches[first, second] = branch
    if observed:
        return {
            f"{s:+d},{t:+d}": float(np.vdot(a, a).real)
            for (s, t), a in branches.items()
        }
    return {
        str(2 * displacement): float(
            np.linalg.norm(
                sum(a for (s, t), a in branches.items() if s + t == displacement)
            )
            ** 2
        )
        for displacement in (-2, 0, 2)
    }


def native_fringe(spin, kick, arm):
    """One native cross-SWAP, both retained 6D registers and a second SWAP sign."""
    marked = np.r_[spin, np.zeros(3)]
    blank = np.eye(6)[3]
    initial = np.outer(marked, blank)
    if arm == "sharp_before_comparison":
        initial = np.exp(1j * kick * EDGES[1][0]) * initial
    weights = []
    for i in SIGNS:
        branch = (initial + i * initial.T) / 2
        phi = np.pi / 2 + (0 if arm == "sharp_before_comparison" else kick)
        phase = np.diag(np.r_[np.full(3, np.exp(1j * phi)), np.ones(3)])
        branch = branch @ phase.T
        if arm == "sector_record":
            eff = operators(*EDGES[1], int(i < 0))
            sectors = [a @ branch @ b.T for a, b in product(eff, repeat=2)]
        else:
            sectors = [branch]
        for j in SIGNS:
            weights.append(
                float(sum(np.linalg.norm((v + j * v.T) / 2) ** 2 for v in sectors))
            )
    return weights


def native_positions(spin, kick):
    """Repeated service of the same two real endpoints, with both signs and sectors read."""
    departure = np.r_[spin, np.zeros(3)]
    blank = np.eye(6)[3]
    initial = np.outer(departure, blank)
    histories = {"": initial}
    sector_phase = np.diag(np.r_[np.full(3, np.exp(1j * kick)), np.ones(3)])
    for _ in range(2):
        updated = {}
        for key, state in histories.items():
            # Each prior location read has a sharp result, so this physical phase
            # gradient preserves the next endpoint probabilities in every branch.
            kicked = state @ sector_phase.T
            for sign in SIGNS:
                cross = (kicked + sign * kicked.T) / 2
                local = operators(*EDGES[1], int(sign < 0))
                for there in (0, 1):
                    output = local[there] @ cross @ local[1 - there].T
                    updated[key + f"{sign:+d}{there}"] = output
        histories = updated
    return {k: float(np.vdot(v, v).real) for k, v in histories.items()}
