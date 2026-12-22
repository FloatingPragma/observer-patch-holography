"""Triangle service in one material triplet and independently calibrated routing controls."""
from itertools import combinations, product
import math

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law

WORDS = tuple(product(range(3), repeat=3))
INDEX = {word: i for i, word in enumerate(WORDS)}
SPACE = len(WORDS)
LOCAL_EDGES = ((0, 2), (0, 1), (1, 2))


def face(port):
    graph = {p: set() for p in range(12)}
    for a, b in law.LABELLING:
        graph[a].add(b)
        graph[b].add(a)
    neighbour = min(graph[port])
    return (port, neighbour, min(graph[port] & graph[neighbour]))


def reference_rotation(edge, sector, contrast):
    """SO(3) Rodrigues calibration from the independently specified port vectors."""
    a, b = law.port_vectors()[sector][list(edge)]
    vec = -law.THETA * (contrast * (a + b) / 4 + contrast**2 * np.cross(a, b) / 8)
    return Rotation.from_rotvec(vec).as_matrix()


def local_pulse(sites, edge, modes, sector, contrast):
    actual = tuple(sites[j] for j in edge)
    block = slice(3 * sector, 3 * sector + 3)
    K = law.seam_kraus(actual, contrast)
    if np.linalg.norm(K[1 - sector][:, block]) > 1e-13:
        raise ValueError("An environmental sector flag can distinguish these paths")
    correction = reference_rotation(actual, sector, contrast).T
    measured_frame = modes.conj().T @ correction @ K[sector][block, block] @ modes
    factors = [measured_frame if j in edge else np.eye(3) for j in range(3)]
    return np.kron(np.kron(factors[0], factors[1]), factors[2])


def permutation(edge, graded=False, order=(0, 1, 2)):
    """Lift a spatial permutation to ordinary slots or the ordered exterior basis."""
    move = list(range(3))
    a, b = edge
    move[a], move[b] = b, a
    matrix = np.zeros((SPACE, SPACE))
    for source_index, word in enumerate(WORDS):
        target = tuple(word[move[j]] for j in range(3))
        occupied = [move[j] for j in order if word[j] != 0]
        crossings = sum(order.index(left) > order.index(right)
                        for left, right in combinations(occupied, 2))
        matrix[INDEX[target], source_index] = (-1) ** crossings if graded else 1
    return matrix


def routing(pulses, edges, arm):
    direct, attempted = np.eye(SPACE), np.eye(SPACE)
    stages = []
    for edge in edges:
        local = pulses[edge]
        direct = local @ direct
        attempted = local @ attempted
        if arm != "native":
            attempted = permutation(edge, graded=arm in ("exterior", "recorded_path")) @ attempted
        stages.append(attempted)
    return direct, stages


def ket(word):
    return np.eye(SPACE)[:, INDEX[word]]


def visibility(direct, attempted, state, recorded=False):
    return 0j if recorded else np.vdot(direct @ state, attempted @ state)


def route_probabilities(stages, edges, state):
    occupied = [True, True, False]
    records = []
    for stage, (a, b) in zip(stages, edges, strict=True):
        occupied[a], occupied[b] = occupied[b], occupied[a]
        mask = [tuple(i != 0 for i in word) == tuple(occupied) for word in WORDS]
        amplitude = stage @ state
        records.append(float(np.vdot(amplitude[mask], amplitude[mask]).real))
    return records


def bells(crossed=False):
    """Three physical slots times two stationary qubit references."""
    source = np.zeros((SPACE, 4))
    for i, j in product(range(2), repeat=2):
        word = (j + 1, i + 1, 0) if crossed else (i + 1, j + 1, 0)
        source[INDEX[word], 2 * i + j] = 0.5
    return source


def double_bell_probability(delivered, crossed=False):
    """Ignore the third site when the two record owners compare their Bell flags."""
    # Sum the squared projection for each mutually exclusive third-site outcome.
    target = bells(crossed).reshape(3, 3, 3, 4)[:, :, 0, :]
    components = np.einsum("abr,abcr->c", target.conj(), delivered.reshape(3, 3, 3, 4))
    return float(np.vdot(components, components).real)


def sources():
    return {
        "vacuum": ket((0, 0, 0)),
        "one_shared": (ket((1, 0, 0)) + ket((0, 1, 0))) / math.sqrt(2),
        "two_identical": ket((1, 1, 0)),
    }

