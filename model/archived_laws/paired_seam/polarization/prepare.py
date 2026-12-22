"""Open preparation by a ballot comparison, local sorting and equal-duration gates."""

from dataclasses import dataclass
from math import atan, pi, sin, sqrt

import numpy as np

from ..reader import Band
from .law import LABELS
from .readout import trace
from .selection import transport_bounds


def atomic_minimum(law):
    """Enumerate the two parity occupations, each with two spin slots."""
    energies = {}
    for q in LABELS:
        energy = law.cost*q*q
        for strength, copies in law.blocks().values():
            energy += copies * min(q * strength * (a-b) for a in range(3) for b in range(3))
        energies[q] = energy
    best = min(energies.values())
    winners = sorted(q for q in LABELS if abs(energies[q] - best) < 1e-10)
    if len(winners) != 2 or winners[0] != -winners[1] or law.exchange == 0:
        raise ValueError("Need two isolated opposite atomic minima")
    return winners[1], best


def agree(g):
    """Forward the greatest ballot and its origin until all comparisons agree."""
    ballots = g["ballot"]
    n = g["n"]
    if len(np.unique(ballots)) != n:
        raise ValueError("Ballot tie")
    winner = np.arange(n)
    panel = np.column_stack((winner, g["nb"]))
    for depth in range(n):
        offers = winner[panel]
        updated = offers[np.arange(n), np.argmax(ballots[offers], axis=1)]
        if np.array_equal(updated, winner):
            if np.any(winner != winner[0]):
                raise ValueError("No common ballot")
            return int(winner[0]), depth
        winner = updated
    raise ArithmeticError("Ballot flood did not settle")


@dataclass(frozen=True)
class Reset:
    label: int
    outgoing: np.ndarray
    deposited: np.ndarray
    load_work: float


def reset(law, root, counters, modes):
    """Input is the recorded counter and X occupations in order +up,+down,-up,-down.

    Keep filled reservoir slots and records. Signed deposits count each component
    separately. Work is the change of the active home terms with links disabled.
    """
    q, bits = np.asarray(counters), np.asarray(modes)
    if (q.ndim != 1 or not 0 <= root < len(q) or not np.isin(q, LABELS).all()
            or bits.shape != (len(q), 5, 4) or not np.isin(bits, [0, 1]).all()):
        raise ValueError("Invalid measured preparation")
    r, minimum = atomic_minimum(law)
    sign = -1 if q[root] < 0 else 1
    # A reset swaps the four slots with a local half-filled reservoir. The
    # negative parity of the signed X term is filled for the chosen orientation.
    counts = bits.astype(int)
    strengths = np.array([g for g, copies in law.blocks().values() for _ in range(copies)])
    signed = counts[:, :, :2].sum(axis=2) - counts[:, :, 2:].sum(axis=2)
    incoming = law.cost*np.square(q, dtype=float) + q*(signed @ strengths)
    costs = sign*r * strengths[:, None] * np.array([1, 1, -1, -1])
    target = np.broadcast_to((costs < 0).astype(int), counts.shape)
    outgoing = law.cost*r*r + (target * costs).sum(axis=(1, 2))
    if not np.allclose(outgoing, minimum, rtol=0, atol=1e-10):
        raise ArithmeticError("Reset missed a local minimum")
    deposits = (counts - target).sum(axis=2)
    return Reset(sign*r, target, deposits, float((outgoing - incoming).sum()))


@dataclass(frozen=True)
class Error:
    angle: float
    projector: float
    missed_weight: float
    excess_work: float


def gate_bound(info, mass, copies, step, gates):
    """Uniform over all kinetic lines, with one common gate in the clock band."""
    m = abs(mass)
    if (not m or not isinstance(gates, int) or gates < 1 or step.low <= 0 or
            step.high * sqrt(info.norm_squared + m*m) > pi/2):
        raise ValueError("Need a gapped path and a gate on the first rising arc")
    ratio = sqrt(info.norm_squared) / m
    turn = atan(ratio) / 2
    error = ratio / (4*gates) * ((2 + sqrt(2) + turn) / sin(m * step.low) + turn)
    missed = 2 * info.homes * copies * error**2
    return Error(turn, error, missed, 2 * sqrt(info.norm_squared + m*m) * missed)


def ramp(mass, kinetic, step, gates):
    """Propagate the occupied spinor on every kinetic line. No adiabatic approximation."""
    if not mass or not isinstance(gates, int) or gates < 1 or step <= 0:
        raise ValueError("Invalid ramp")
    x = np.asarray(kinetic, dtype=float)
    a = np.ones_like(x, dtype=complex) / sqrt(2)
    b = -np.sign(mass) * a
    for j in range(1, gates + 1):
        z = x * (j / gates)
        e = np.hypot(mass, z)
        c = np.cos(step * e)
        s = -1j * np.sin(step * e) / e
        a, b = c*a + s*(z*a + mass*b), c*b + s*(mass*a - z*b)
    orbitals = np.array([a, b])
    if np.max(abs(np.sum(abs(orbitals)**2, axis=0) - 1)) > 1e-9:
        raise ArithmeticError("Nonunitary ramp")
    return orbitals


def leakage(mass, kinetic, orbitals):
    """Probability of the positive final band on each line."""
    a, b = orbitals
    x = np.asarray(kinetic)
    e = np.hypot(mass, x)
    return (abs(a + (x*a + mass*b) / e)**2 + abs(b + (mass*a - x*b) / e)**2) / 4


def removal(t, mass, step, gates, delay):
    """Success deficit against a matched ramp without removal, after the same delay."""
    eigen, modes = np.linalg.eigh(t.toarray())
    a, b = ramp(mass, eigen, step, gates)
    energy = np.hypot(mass, eigen)
    c = np.cos(delay * energy)
    s = -1j * np.sin(delay * energy) / energy
    new = c*a + s*(eigen*a + mass*b), c*b + s*(mass*a - eigen*b)
    deficit = np.zeros(len(eigen) // 2)
    # Each block of the evolved rank-one line projector maps the two
    # localized launch spins into all receiving spins. Sum over parities.
    for start in (a, b):
        for end in new:
            response = modes @ ((end * start.conj())[:, None] * modes[:2].conj().T)
            deficit += (abs(response.reshape(-1, 2, 2))**2).sum(axis=(1, 2)) / 2
    if abs(deficit.sum() - 1) > 1e-9:
        raise ArithmeticError("Lost removal probability")
    return deficit, leakage(mass, eigen, (a, b))


def prepare(g, t, law, calibration, gates=16384):
    """Bounds apply to every recorded reset input. Include one public stress input."""
    root, depth = agree(g)
    r, minimum = atomic_minimum(law)
    # A deterministic test word from the ballots. No archived material reading.
    words = g["ballot"].astype(np.uint64)
    q = (words % 7).astype(int) - 3
    inputs = ((words[:, None] >> np.arange(20, dtype=np.uint64)) & 1).reshape(-1, 5, 4)
    record = reset(law, root, q, inputs)
    if r != calibration["selection"].magnitude:
        raise ValueError("Atomic order does not match the interacting ground sector")
    _, _, step = trace(calibration["erased"], calibration["absolute_error"])
    info = transport_bounds(t)
    reports = {name: gate_bound(info, strength*r, copies, step, gates)
               for name, (strength, copies) in law.blocks().items()}
    cost = sum(e.excess_work for e in reports.values())
    # Trace estimates for the work of connecting the contacts and the
    # probability of a clean ground preparation with an abrupt switch.
    square_trace = float(np.vdot(t.data, t.data).real)
    lower = upper = sudden = 0.
    for strength, copies in law.blocks().values():
        mass = strength * r
        top = sqrt(info.norm_squared + mass*mass)
        lower -= copies * square_trace / (2 * mass)
        upper -= copies * square_trace / (top + mass)
        sudden -= copies * square_trace / (2 * top * (top + mass))
    return {"ballot_origin": root, "message_depth": depth, "magnitude": r,
            "stress_input": {"label": record.label, "load_work": record.load_work,
                             "reservoir_change": record.deposited.sum(axis=0).tolist()},
            "ramp_work": Band(lower, upper + cost), "sudden_log_success_upper": sudden,
            "minimum_per_home": minimum, "gates": gates, "clock_step": step,
            "blocks": reports, "excess_work_bound": cost,
            "missed_ground_weight": sum(e.missed_weight for e in reports.values()),
            "removal_error": 2*sqrt(2)*reports["weak"].projector}
