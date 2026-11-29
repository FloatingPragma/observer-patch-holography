"""The measured emitter seam, extracted outgoing specimen, and signed path readout."""

from functools import cache
from itertools import product
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.executable_model import cell
from ..native_energy_transfer.__main__ import references

EDGE = (0, 1)
F = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
W = [candidate.pair_kraus(candidate.seam_kraus(EDGE, s)) for s in (0.0, math.sqrt(2))]
EFFECT = [(np.eye(36) + sign * F) / 2 for sign in (1, -1)]


@cache
def local(sector, i, j, ordinary=False):
    modes, _ = references()[0][sector]
    initial = np.kron(modes[:, i], modes[:, j])
    basis = np.kron(modes[:, :2], modes[:, :2])
    tables = np.zeros((2, 2, 2))
    material = []
    for sign in (0, 1):
        projected = EFFECT[sign] @ initial
        rays = [
            op @ (initial * np.linalg.norm(projected) if ordinary else projected)
            for op in W[sign]
        ]
        density = sum(np.outer(ray, ray.conj()) for ray in rays)
        reduced = basis.conj().T @ density @ basis
        tables[sign] = np.real(np.diag(reduced)).reshape(2, 2)
        material.append(density)
    if abs(tables.sum() - 1) > 1e-12 or tables.min() < -1e-12:
        raise ArithmeticError("hot/cold code has an unrecorded disposition")
    return np.maximum(0, tables), material


@cache
def emission(sector):
    modes, spacing = references()[0][sector]
    g, e = modes[:, 0], modes[:, 1]
    selected = np.kron(np.outer(g, g.conj()), np.outer(e, e.conj()))
    packed = sum(selected @ rho @ selected for rho in local(sector, 1, 0)[1])
    pr = float(np.trace(packed).real)
    out = np.trace(packed.reshape(6, 6, 6, 6), axis1=0, axis2=2) / pr
    # The same actual cooled source and emitted receiver undergo a second
    # retained comparison. Both signs prepare the two paths with known parity.
    ge, eg = np.kron(g, e), np.kron(e, g)
    split = []
    for s, raw in enumerate(local(sector, 0, 1)[1]):
        target = (ge + (-1) ** s * eg) / math.sqrt(2)
        split.append(float(np.linalg.norm(raw - 0.5 * np.outer(target, target.conj()))))
    return out, pr, float(spacing[1]), split


def path_bank(sector, arm, rng, n, steps=12):
    hot = np.ones(n, dtype=np.int8) if arm != "cold" else np.zeros(n, dtype=np.int8)
    resident = np.zeros(n, dtype=np.int8)
    times = np.zeros(n, dtype=np.int8)
    count = np.zeros(n, dtype=np.int8)
    history = []
    for k in range(1, steps + 1):
        incoming = resident.copy() if arm == "reuse" else np.zeros(n, dtype=np.int8)
        src = hot.copy()
        counts = np.zeros((2, 2, 2, 2, 2), dtype=int)
        for i, j in product((0, 1), repeat=2):
            idx = np.flatnonzero((src == i) & (incoming == j))
            if not len(idx):
                continue
            probs = local(sector, i, j, arm == "ordinary")[0].ravel()
            moves = rng.choice(8, p=probs / probs.sum(), size=len(idx))
            sign, word = np.divmod(moves, 4)
            hot[idx], resident[idx] = np.divmod(word, 2)
            counts[i, j] = np.bincount(moves, minlength=8).reshape(2, 2, 2)
        times[(times == 0) & (resident == 1)] = k
        count += resident
        history.append(counts.tolist())
    terminal = np.zeros((2, steps + 1), dtype=int)
    np.add.at(terminal, (hot, count), 1)
    return {
        "first_positive_output_time_zero_is_none": np.bincount(
            times, minlength=steps + 1
        ).tolist(),
        "end_source_level_by_number_of_positive_receiver_reads": terminal.tolist(),
        "per_offer_incoming_source_receiver_outgoing_sign_source_receiver": history,
    }


def material_momentum(rho, host_sector, polarity, initial):
    # The original rotor acts on the outgoing six-slot material, with the
    # three copies of the same known ground host supplying its reference.
    k = np.arange(41)
    x = np.arange(41)
    angles = np.exp(2j * np.pi * np.outer(k - initial, x) / 41).conj() / 41
    projected = []
    for b in range(2):
        phase = np.exp(2j * np.pi * x * polarity * 3 * (b - host_sector) / 41)
        projected.append(angles @ phase)
    weights = []
    for u, v in zip(*projected):
        op = u * candidate.SECTORS[0] + v * candidate.SECTORS[1]
        weights.append(float(np.trace(op @ rho @ op.conj().T).real))
    p = np.maximum(weights, 0)
    return p / p.sum()


def receiving_route():
    board = cell()

    def extend(path):
        if len(path) == board.n - 1:
            return path
        for y in sorted(board.neighbours[path[-1]]):
            if y and y not in path:
                result = extend([*path, y])
                if result:
                    return result
        return None

    return extend([1])


def words(route):
    ix = {v: i for i, v in enumerate(route)}
    edges = [(ix[a], ix[b]) for a, b in cell().seams if a and b]
    ordered = [(j, j + 1) for j in range(len(route) - 1)]
    return {
        "path_forward": ordered,
        "path_reverse": ordered[::-1],
        "all_receiving_edges": sorted(edges),
        "whole_exchange_control": ordered,
    }


def sweep(n, contacts, control=False):
    total = np.eye(n)
    for a, b in contacts:
        perm = np.eye(n)
        perm[[a, b]] = perm[[b, a]]
        local_step = perm if control else (np.eye(n) + perm) / 2
        total = local_step @ total
    return total


def branch_check():
    max_neg = max_plus = 0.0
    for b in (0, 1):
        modes, _ = references()[0][b]
        g, e = modes[:, :2].T
        vacuum = np.kron(g, g)
        x = np.outer(np.kron(e, g), vacuum.conj())
        for edge in cell().seams:
            for oriented in (edge, edge[::-1]):
                for sign, s in ((0, 0.0), (1, 0.0), (1, math.sqrt(2))):
                    out = sum(
                        (k @ EFFECT[sign]) @ x @ (k @ EFFECT[sign]).conj().T
                        for k in candidate.pair_kraus(candidate.seam_kraus(oriented, s))
                    )
                    err = np.max(np.abs(out - (0 if sign else EFFECT[0] @ x)))
                    if sign:
                        max_neg = max(max_neg, float(err))
                    else:
                        max_plus = max(max_plus, float(err))
    return {
        "max_negative_branch_cross_term": max_neg,
        "max_positive_branch_minus_mean": max_plus,
        "oriented_seams": 60,
        "tested_sectors": 2,
    }
