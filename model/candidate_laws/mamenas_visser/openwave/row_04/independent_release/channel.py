"""Reference-entangled calibration of a complete, potentially nonlocal two-port channel."""
import math
from functools import cache

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law

D = 9
BELL_SHOTS = 2**36
SOURCE_SHOTS = 2**32
SCAN_SHOTS = 2**16
LAB_SEEDS = (640411, 640412)
EDGES = tuple(e for a, b in law.LABELLING for e in ((a, b), (b, a)))
STOPS = (0, 1, 11, 37, 150)
NATIVE_SETTINGS = len(EDGES) * 2
SET_COUNT = NATIVE_SETTINGS * len(LAB_SEEDS)
FAIL_JOINT = .004
SOURCE_FAIL = .001
INPUT = [6*a+b for a in range(3) for b in range(3)]
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
SECTOR = np.diag([1.] * 9 + [0.] * 9)


@cache
def local_operators(edge, active):
    return law.seam_kraus(edge, math.sqrt(2) if active else 0.)


def reference_turn(edge, active):
    """Independent realization of the proposed single-register decoder in its laboratory frame."""
    x, y = law.port_vectors()[0][list(edge)]
    s = math.sqrt(2) if active else 0.
    axis = -law.THETA * (s*(x+y)/4 + s*s*np.cross(x,y)/8)
    turn = np.zeros((6, 6))
    turn[:3, :3] = Rotation.from_rotvec(axis).as_matrix()
    return turn


def bell_effects(turn):
    ideal = turn[:, :3].ravel() / math.sqrt(3)
    hit = np.outer(ideal, ideal.conj())
    return (hit, SECTOR - hit, np.eye(18) - SECTOR)


def process_table(operators, left, right):
    """Joint 'Bell pass, orthogonal in sector, leakage' counts on a normalized Choi input."""
    a, b = bell_effects(left), bell_effects(right)
    probs = np.zeros((3, 3))
    for m in operators:
        # These amplitudes are ordered by (output A, ref A), (output B, ref B).
        state = m.reshape(6, 6, 3, 3).transpose(0, 2, 1, 3).reshape(18, 18) / math.sqrt(D)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                post = x @ state @ y.T
                probs[i, j] += np.vdot(post, post).real
    if abs(probs.sum() - 1) > 2e-13 or probs.min() < 0:
        raise ArithmeticError("incomplete Bell/leakage instrument")
    # Only remove machine roundoff after checking completeness. The tiny wrong
    # projectors are squared amplitudes on mathematically orthogonal subspaces.
    return np.round(probs, 15) / np.round(probs, 15).sum()


def process_inputs(edge, active, kind):
    one = local_operators(edge, active)
    joint = [m[:, INPUT] for m in law.pair_kraus(one) if np.any(m[:, INPUT])]
    if kind == "native":
        return joint
    if kind == "quarter_exchange":
        return [math.sqrt(.75)*m for m in joint] + [.5 * (SWAP @ m) for m in joint]
    if kind == "coherent_half_exchange":
        interaction = (np.eye(36) + 1j*SWAP) / math.sqrt(2)
        return [interaction @ m for m in joint]
    if kind == "sector_erasure":
        # Replace the two delivered triplets by independent tracial material.
        # Input basis j, output basis i are the complete restricted Kraus family.
        basis = np.eye(36)[:, INPUT]
        return [np.outer(basis[:, i], np.eye(D)[j]) / math.sqrt(D) for i in range(D) for j in range(D)]
    raise ValueError(kind)


def chart(edge, active, kind, rng):
    turn = reference_turn(edge, active)
    p = process_table(process_inputs(edge, active, kind), turn, turn)
    draws = rng.multinomial(BELL_SHOTS, p.ravel()).reshape(3, 3)
    return {"edge": edge, "active": active, "draws": draws.tolist(),
            "joint_bell_prediction": float(p[0, 0])}


def upper_error(failures, trials, alpha):
    """Exact one-sided Clopper-Pearson limit, including zero and complete failure."""
    if not 0 <= failures <= trials or not 0 < alpha < 1 or trials <= 0:
        raise ValueError("invalid binomial bank")
    if failures == 0:
        return -math.expm1(math.log(alpha) / trials)
    if failures == trials:
        return 1.
    return float(beta.isf(alpha, failures + 1, trials - failures))


def pace(miss_upper):
    # d is the dimension of *both* inputs on the calibrated subspace.
    return min(1., D*math.sqrt(miss_upper))


def calibration(rng):
    native = [chart(edge, active, "native", rng) for edge in EDGES for active in (False, True)]
    upper = max(upper_error(BELL_SHOTS-row["draws"][0][0], BELL_SHOTS, FAIL_JOINT/SET_COUNT) for row in native)
    controls = {k: chart(EDGES[0], True, k, rng)
                for k in ("quarter_exchange", "coherent_half_exchange", "sector_erasure")}
    return {"settings": native, "controls": controls, "one_contact_infidelity_upper": upper,
            "one_contact_distance_upper": pace(upper)}
