"""Source, balanced cyclic impulse and last physical crossing on the guide."""

from functools import cache
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from ...row_30.native_record.receiver import restriction
from ...row_30.native_record.routing import evolve, route
from ..native_energy_transfer.__main__ import branches, references


def projector(ray):
    return np.outer(ray, ray.conj())


@cache
def source(arm):
    (modes, _), _ = references()[0]
    e, f = modes[:, 1], modes[:, 2]
    initial = np.kron(e if arm == "cold" else f, e)
    branch = branches()
    if arm == "ordinary":
        branch = [[op / math.sqrt(2) for op in candidate.pair_kraus(
            candidate.seam_kraus((0, 1), strength))] for strength in (0, math.sqrt(2))]
    select = np.kron(projector(e), projector(f))
    effects = [projector(v) for v in modes.T] + [candidate.SECTORS[1]]
    table = np.zeros((2, 4, 4))
    kept = np.zeros((6, 6), complex)
    for i, operators in enumerate(branch):
        evolved = candidate.channel(operators, projector(initial))
        for u, left in enumerate(effects):
            for v, right in enumerate(effects):
                table[i, u, v] = np.trace(evolved @ np.kron(left, right)).real
        selected = select @ evolved @ select
        kept += np.trace(selected.reshape(6, 6, 6, 6), axis1=0, axis2=2)
    table[abs(table) < 1e-14] = 0
    if abs(table.sum()-1) > 1e-12 or table.min() < 0:
        raise ArithmeticError("incomplete source level and sign banks")
    if arm == "hot":
        if np.linalg.norm(kept - .5*projector(f)) > 1e-12:
            raise ArithmeticError("changed collector on the selected outlet")
    elif np.linalg.norm(kept) > 1e-13:
        raise ArithmeticError("false emitted excitation")
    return table, kept


def cyclic(n, k):
    return np.exp(2j*math.pi*k*np.arange(n)/n)/math.sqrt(n)


@cache
def plate(n, impulse, support_on=True):
    """Project the localized mark without replacing it, apply the two-body plate."""
    zero = cyclic(n, 0)
    localized = np.eye(n)[0]
    prepared = projector(zero) @ localized
    admitted = float(np.vdot(prepared, prepared).real)
    x, y = np.indices((n, n))
    phase = np.exp(2j*math.pi*impulse*(x - int(support_on)*y)/n)
    joint = phase * np.outer(prepared/math.sqrt(admitted), zero)
    rotor = -impulse if support_on else 0
    # Conditional payload vector from the actual recoiling support output.
    payload = joint @ cyclic(n, rotor).conj()
    momentum = abs(np.fft.fft2(joint, norm="ortho"))**2
    if np.linalg.norm(payload-cyclic(n, impulse)) > 1e-12:
        raise ArithmeticError("support read did not deliver the expected actual stock")
    if abs(momentum[impulse % n, rotor % n] - 1) > 1e-12:
        raise ArithmeticError("unresolved joint impulse")
    residual = float(np.max(abs(phase - np.roll(phase, (1, 1), (0, 1)))))
    return admitted, payload, momentum, residual


@cache
def apparatus(level, arm):
    guide = route(level)
    live = arm != "disconnected"
    axial, rails, active = restriction(math.sqrt(2))
    coin = np.eye(2) if arm == "idle" else active
    (modes, _), _ = references()[0]
    if abs(np.vdot(axial, modes[:, 1])) < 1-1e-12:
        raise ArithmeticError("source host differs from guide blank")
    _, collected = source("hot")
    collected_spin = rails.conj().T @ (2*collected) @ rails
    # The initial amplitude is the actual collected f polarization up to a scalar phase.
    spin = rails.conj().T @ modes[:, 2]
    if np.linalg.norm(collected_spin-projector(spin)) > 1e-12:
        raise ArithmeticError("replaced source polarization")
    n = len(guide["cells"])
    # Calibrate the actual destinations of each sign of crossing using each start address.
    displacements = []
    for rail in (0, 1):
        values = set()
        for x in range(n):
            field = np.zeros((n, 2), complex)
            field[x, rail] = 1
            landed = 4*evolve(field, np.eye(2), guide, transport=live)
            coords = np.argwhere(abs(landed) > 1e-12)
            if len(coords) != 1 or abs(abs(landed[tuple(coords[0])])-1) > 1e-12:
                raise ArithmeticError("pulse failed displacement calibration")
            y, z = map(int, coords[0])
            if rail != z:
                raise ArithmeticError("route interchanges the two pulse pointers")
            values.add((y-x+n//2) % n-n//2)
        if len(values) != 1:
            raise ArithmeticError("direction depends on starting site")
        displacements.append(values.pop())
    return guide, coin, spin, tuple(displacements)


def physical_mode(guide, coin, payload, live):
    columns = []
    for polar in np.eye(2):
        wave = payload[:, None] * polar
        out = 4*evolve(wave, coin, guide, transport=live)
        column = payload.conj() @ out
        if np.linalg.norm(out - payload[:, None]*column) > 1e-12:
            raise ArithmeticError("actual routed mode leaves its measured winding")
        columns.append(column)
    mode = np.column_stack(columns)
    if np.linalg.norm(mode.conj().T@mode-np.eye(2)) > 1e-12 or abs(np.linalg.det(mode)-1) > 1e-12:
        raise ArithmeticError("conditional route is not the enrolled two-band mode")
    return mode


def bands(mode):
    signed = (mode.conj().T-mode)/(2j)
    width = np.linalg.norm(signed)/math.sqrt(2)
    if width < 1e-12:
        return {"degenerate": np.eye(2)}
    upper = (np.eye(2)+signed/width)/2
    lower = np.eye(2)-upper
    for p in (upper, lower):
        if max(np.linalg.norm(p@p-p), np.linalg.norm(mode@p-p@mode)) > 1e-12:
            raise ArithmeticError("frequency sorter is not repeatable on the admitted period")
    return {"upper": upper, "lower": lower}


def last_crossings(level, arm, impulse, sort, stop):
    guide, coin, spin, _ = apparatus(level, arm)
    n = len(guide["cells"])
    _, payload, _, _ = plate(n, impulse)
    live = arm != "disconnected"
    mode = physical_mode(guide, coin, payload, live)
    projectors = bands(mode) if sort else {"unread": np.eye(2)}
    records = {}
    for name, effect in projectors.items():
        field = np.outer(payload, effect @ spin)
        for _ in range(stop-1):
            field = 4*evolve(field, coin, guide, transport=live)
        # The pointer subtracts x before the last route and adds the actual y
        # afterwards. Equal pointer bins interfere before probabilities are read.
        pointer = np.zeros((n, n, 2), complex)
        rows = np.arange(n)
        for x in range(n):
            marked = np.zeros_like(field)
            marked[x] = field[x]
            landed = 4*evolve(marked, coin, guide, transport=live)
            pointer[(rows-x) % n, rows] += landed
        distances = (abs(pointer)**2).sum(axis=(1, 2))
        if distances[2:n-1].sum() > 1e-12:
            raise ArithmeticError("the measured last route traversed more than one ring link")
        record = distances[[-1, 0, 1]]
        record[abs(record)<1e-14] = 0
        records[name] = record
    if abs(sum(x.sum() for x in records.values())-1) > 1e-12:
        raise ArithmeticError("frequency and crossing records incomplete")
    return records, float(np.trace(mode).real/2)
