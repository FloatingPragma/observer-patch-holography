"""Retain every comparison sign and each sector flag on the three native contacts."""

from functools import cache
import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.stock_transport import (
    __main__ as retained,
)
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange

FACE = exchange.face(4)
FORWARD = tuple((FACE[a], FACE[b]) for a, b in exchange.LOCAL_EDGES)
SIGNS = ("+", "-")
IDENTITY = np.eye(3)
F = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)


@cache
def pulse(edge, sign):
    # Registered formation matrices and an independent Rodrigues calibration.
    return retained.receiver_frame(edge, sign).conj().T @ retained.spin(edge, sign)


def stock_signs(pminus):
    return [(s, p) for s, p in zip(SIGNS, (1 - pminus, pminus), strict=True) if p]


def preparations(kind, modes):
    if kind == "bell":
        return [("R", 1.0, np.eye(9) / 3, 1 / 3)]
    right = modes[:, 1 if kind == "identical" else 2]
    wave = np.kron(modes[:, 1], right)[:, None]
    branches = []
    for index, sign in enumerate(SIGNS):
        output = (wave + (-1) ** index * F @ wave) / 2
        chance = float(np.vdot(output, output).real)
        if chance < 1e-13:
            continue
        out = output / math.sqrt(chance)
        local = pulse(FACE[:2], sign)
        out = np.kron(local, local) @ out
        # Marginal self sign on independent exact copies, used on each subsequent hop.
        matrix = out.reshape(3, 3)
        marg = matrix @ matrix.conj().T
        pminus = (1 - np.trace(marg @ marg).real) / 2
        pminus = float(np.clip(pminus, 0.0, 0.5)) if abs(pminus) > 1e-13 else 0.0
        branches.append(("++" + sign + "11", chance, out, pminus))
    return branches


def itineraries(edges, pminus, fresh=False):
    """Emit all successful sign/sector words and every first stalled disposition."""
    paths = [("", 1.0, {FACE[0]: 0, FACE[1]: 1, FACE[2]: None}, [], [])]
    failed = []
    for edge in edges:
        a, b = edge
        following = []
        for word, mass, places, turns, moves in paths:
            at_a = places[a] is not None
            if at_a == (places[b] is not None):
                raise ValueError("A continuing hop requires one core and a blank")
            owner = places[a] if at_a else places[b]
            for self_sign, ps in stock_signs(pminus):
                aa, bb = (self_sign, "+") if at_a else ("+", self_sign)
                for cross in SIGNS:
                    for moved, pm in (
                        [(False, 1.0)] if fresh else [(False, 0.5), (True, 0.5)]
                    ):
                        after = places.copy()
                        if moved:
                            after[a], after[b] = after[b], after[a]
                        flags = (
                            f"{int(after[a] is not None)}{int(after[b] is not None)}"
                        )
                        key = word + "/" + aa + bb + cross + flags
                        w = mass * ps * 0.5 * pm
                        if moved:
                            following.append(
                                (
                                    key,
                                    w,
                                    after,
                                    turns + [(owner, edge, cross)],
                                    moves + [cross],
                                )
                            )
                        else:
                            failed.append((key + "/stay", w))
        paths = following
    return failed, paths


def final_state(source, places, turns, moves, first_phase):
    """Output conditioned on this complete record, ordered at terminal sites A,B."""
    frames = [IDENTITY.copy(), IDENTITY.copy()]
    for who, edge, sign in turns:
        frames[who] = pulse(edge, sign) @ frames[who]
    if (places[FACE[0]], places[FACE[1]], places[FACE[2]]) != (1, 0, None):
        raise ValueError("Successful itinerary did not transpose the two entire cores")
    scalar = (-1) ** moves.count("-") * np.exp(1j * first_phase)
    return scalar * F @ np.kron(*frames) @ source


def outcomes(kind, modes, edges, arm, dial=0.0, first_phase=0.0):
    """Conditional on both optical source heralds. Return the complete joint law."""
    distributed = {}
    for prep, p0, source, pminus in preparations(kind, modes):
        failed, arrived = itineraries(edges, pminus, arm == "fresh")
        for word, weight in failed:
            distributed[prep + word] = p0 * weight
        for word, mass, places, turns, moves in arrived:
            final = final_state(source, places, turns, moves, first_phase)
            weight = p0 * mass
            prefix = prep + word
            if kind == "bell":
                target = F @ source if arm == "crossed" else source
                success = float(abs(np.vdot(target, final)) ** 2)
                distributed[prefix + "/pass"] = weight * success
                distributed[prefix + "/miss"] = weight * (1 - success)
                continue
            operator = -F if arm == "odd_contact" else F
            for aa, pa in stock_signs(pminus):
                for bb, pb in stock_signs(pminus):
                    for i, cross in enumerate(SIGNS):
                        branch = (
                            final + (-1) ** i * np.exp(1j * dial) * operator @ final
                        ) / 2
                        setting_minus = cross == "-" and not (aa == "-" and bb == "-")
                        turn = retained.spin(FACE[:2], "-" if setting_minus else "+")
                        serviced = np.kron(turn, turn) @ branch
                        chance = float(np.vdot(serviced, serviced).real)
                        tail = aa + bb + cross + "11"
                        distributed[prefix + "/" + tail] = weight * pa * pb * chance
    if (
        abs(sum(distributed.values()) - 1.0) > 1e-10
        or min(distributed.values()) < -1e-12
    ):
        raise ValueError("Incomplete sign or sector record")
    return distributed


def first_record_kernel():
    """All four retained public records of one opposite-sector contact."""
    out = {}
    for i, s in enumerate(SIGNS):
        for moved in (False, True):
            keep = np.diag([float(not moved), float(moved)])
            split = np.array([1, (-1) ** i], dtype=complex) / 2
            out[(s, moved)] = keep @ split
    return out
