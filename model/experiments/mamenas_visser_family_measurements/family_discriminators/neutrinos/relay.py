"""Selective two-port comparison circuits in the first material triplet."""

import numpy as np
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations

EYE = np.eye(3)
I9 = np.eye(9)
SWAP = I9.reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
SYM = (I9 + SWAP) / 2
OMEGA = EYE.ravel() / np.sqrt(3)
TRACE = np.outer(OMEGA, OMEGA)
FIVE = SYM - TRACE
EDGES = tuple(edge for edge in law.LABELLING if 3 in edge and 6 not in edge)


def halfturns():
    vectors = law.port_vectors()[0]
    result = []
    for p in rotations():
        if any(i != p[p[i]] for i in range(12)) or all(i == p[i] for i in range(12)):
            continue
        rotation = np.linalg.lstsq(vectors, vectors[list(p)], rcond=None)[0].T
        if not (
            np.allclose(rotation, rotation.T)
            and np.allclose(rotation @ rotation, EYE)
            and np.isclose(np.trace(rotation), -1)
        ):
            raise ValueError("The carrier twofold did not implement a half turn.")
        result.append(rotation)
    if len(result) != 15:
        raise ValueError("Wrong carrier twofold class.")
    return result


def edge_turn(edge, contrast):
    op, _ = law.seam_kraus(edge, contrast)
    return np.real_if_close(op[:3, :3])


def calibration(rng, starts):
    reference = brentq(
        lambda c: Rotation.from_matrix(edge_turn(EDGES[0], c)).magnitude() - np.pi / 8,
        0,
        np.sqrt(2),
    )
    # Independent pure AA and BB references have exchange plus with certainty.
    # The calibrated AB state at angle beta satisfies sin(beta) = s/sqrt(2).
    minus_probability = reference**2 / 4
    table, turns = [], []
    for edge in EDGES:
        minus = int(rng.binomial(starts, minus_probability))
        booked = np.sqrt(4 * minus / starts)
        applied = np.linalg.matrix_power(edge_turn(edge, booked), 8)
        turns.append(applied)
        table.append(
            {
                "edge": list(edge),
                "AA_BB_AB_minus": [0, 0, minus],
                "booked": round(float(booked), 12),
                "eight_turn_involution_error": round(
                    float(np.linalg.norm(applied @ applied - EYE)), 10
                ),
            }
        )
    return turns, {
        "per_edge_starts": starts,
        "target_contrast": round(float(reference), 12),
        "edges": table,
    }


def menus(turns):
    positive, negative = [], []
    for rotation in turns:
        before = np.kron(EYE, rotation)
        # Two forward half-turn words, including their actual booking error.
        positive.append(before @ SYM @ before)
        negative.append(before @ (I9 - SYM) @ before)
    return np.array(positive), np.array(negative)


def select(rho, family):
    return np.mean(family @ rho @ family.conj().transpose(0, 2, 1), axis=0)


def effects(positive, depth):
    """Success effects after the ordinary plus and k more comparison flags."""
    adjoints = positive.conj().transpose(0, 2, 1)
    effect = I9
    result = [SYM]
    for _ in range(depth):
        effect = select(effect, adjoints)
        result.append(SYM @ effect @ SYM)
    return result


def remote(effect, source, resource):
    """Bob's subnormalized output given a measurement effect on A and B."""
    return np.einsum(
        "jyix,ij,xcyd->cd",
        effect.reshape(3, 3, 3, 3),
        source,
        resource.reshape(3, 3, 3, 3),
    )


def marginal(resource):
    return np.trace(resource.reshape(3, 3, 3, 3), axis1=0, axis2=2)


def prepare_pair(positive, negative, depth):
    # The gateway tensor order is B,C. The half-turn word always acts at
    # the local junction B, which is first here and second in Alice's A,B pair.
    positive = SWAP @ positive @ SWAP
    negative = SWAP @ negative @ SWAP
    initial = I9 / 9
    retained = SYM @ initial @ SYM
    first_refusals = [marginal((I9 - SYM) @ initial @ (I9 - SYM))]
    for _ in range(depth):
        first_refusals.append(marginal(select(retained, negative)))
        retained = select(retained, positive)
    if not np.isclose(
        sum(np.trace(r).real for r in first_refusals) + np.trace(retained).real, 1
    ):
        raise ArithmeticError("Pair preparation lost one of the gateway records.")
    return retained, first_refusals


def admissions(effects_at_depth, source, resource, sacrificial=False):
    previous = I9
    ends = []
    for effect in effects_at_depth:
        refusal = previous - effect
        if sacrificial:
            ends.append(np.trace(refusal).real / 9 * marginal(resource))
        else:
            ends.append(remote(refusal, source, resource))
        previous = effect
    if sacrificial:
        ends.append(np.trace(previous).real / 9 * marginal(resource))
    else:
        ends.append(remote(previous, source, resource))
    if not np.allclose(np.sum(ends, axis=0), marginal(resource), atol=1e-12):
        raise ArithmeticError("Withheld local results changed the distant marginal.")
    return ends
