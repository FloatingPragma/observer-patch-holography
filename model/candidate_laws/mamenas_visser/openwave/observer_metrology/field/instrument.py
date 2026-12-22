"""Local clock, sign and winding instruments on a five-seam circuit."""

from itertools import pairwise

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

N = 5
SHOTS = 2**26
LIMIT = 2**20
RADIUS = float(np.sqrt(2 * np.log(2 * LIMIT / 0.01) / SHOTS))
PLUS, MINUS = np.eye(2)
EQUAL = (PLUS + MINUS) / np.sqrt(2)
ARMS = ("native", "shift", "compensated", "classical", "gapped")
SIGNS = (1, -1)
MU_CONTROL = 0.23
EDGES = {tuple(sorted(edge)) for edge in law.LABELLING}


def ring(center):
    neighbours = {
        next(p for p in edge if p != center) for edge in EDGES if center in edge
    }
    start = min(neighbours)
    route = [start]
    while len(route) < N:
        route.append(
            min(
                p
                for p in neighbours - set(route)
                if tuple(sorted((p, route[-1]))) in EDGES
            )
        )
    if tuple(sorted((start, route[-1]))) not in EDGES:
        raise ValueError("The candidate carrier did not close the pentagon")
    return route


def select(rows):
    chosen = []
    for level in (12, 13):
        for root in range(20):
            options = sorted(
                (row for row in rows if (row["level"], row["root"]) == (level, root)),
                key=lambda row: row["cell"],
            )
            hits = (
                (row, center, ports)
                for row in options
                for word in (sphere.first_word(row),)
                for center in range(12)
                for ports in (ring(center),)
                if not any(word[p] for p in ports)
            )
            chosen.append((level, root, next(hits, None)))
    return chosen


def material(row, ports):
    tape = sphere.steps(row)
    turns = []
    active = []
    for port in ports:
        word, events = rest.material(tape, port, 0, np.sqrt(2))
        axis, circular, coin = rest.modes(word)
        phases = coin.diagonal()
        if (
            np.linalg.norm(word @ axis - axis) > 2e-12
            or np.linalg.norm(word @ circular - circular * phases) > 2e-12
            or abs(phases[1] - phases[0].conjugate()) > 2e-12
        ):
            raise ArithmeticError(
                "Incomplete circular eigenbasis on the returned material"
            )
        turns.append(phases / np.abs(phases))
        active.append(len(events))
    return np.asarray(turns), active


def coherent_word(turns, calibration, arm):
    onsite = turns.copy()
    if arm in ("compensated", "classical", "gapped"):
        onsite *= np.exp(1j * np.asarray(calibration)[:, None] * SIGNS)
    local = np.diag(onsite.ravel())
    if arm == "native":
        return local
    if arm == "gapped":
        coin = np.cos(MU_CONTROL) * np.eye(2) - 1j * np.sin(MU_CONTROL) * np.array(
            [[0, 1], [1, 0]]
        )
        local = np.kron(np.eye(N), coin) @ local
    shift = np.zeros_like(local)
    for j in range(N):
        for h, step in enumerate(SIGNS):
            shift[2 * ((j + step) % N) + h, 2 * j + h] = 1
    return shift @ local


def winding(w, spin):
    return (
        np.exp(2j * np.pi * w * np.arange(N) / N)[:, None] * spin / np.sqrt(N)
    ).ravel()


class Bank:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.functions = 0

    def counts(self, probabilities):
        raw = np.asarray(probabilities, dtype=float).round(13)
        if raw.min() < -1e-11 or abs(raw.sum() - 1) > 1e-10:
            raise ArithmeticError(f"Invalid complete detector distribution {raw!r}")
        p = np.maximum(raw, 0)
        self.functions += len(p) + 1
        return self.rng.multinomial(SHOTS, p / p.sum()).tolist()

    def quadratures(self, amplitude, outside=0.0):
        admitted = 1 - outside
        return [
            self.counts([(admitted + x) / 2, (admitted - x) / 2, outside])
            for x in (amplitude.real, amplitude.imag)
        ]


def quadrature(counts):
    x, y = [(c[0] - c[1]) / SHOTS for c in counts]
    return complex(x, y)


def output_word(word, ticks, classical, source):
    """Evolve the complete vacuum plus one-particle preparation through all outcomes."""
    initial = np.r_[1.0, source] / np.sqrt(2)
    rho = np.outer(initial, initial.conjugate())
    full = np.eye(1 + 2 * N, dtype=complex)
    if classical:
        full[1:, 1:] = word
        for _ in range(ticks):
            # Unread joint site/tag result, including the empty outcome.
            rho = np.diag(rho.diagonal())
            rho = full @ rho @ full.conj().T
    else:
        full[1:, 1:] = np.linalg.matrix_power(word, ticks)
        rho = full @ rho @ full.conj().T
    return rho


def timing(bank, rho, w, spin):
    alpha = 2 * rho[1:, 0].reshape(N, 2)
    local = alpha @ spin.conj()
    ref = np.exp(-2j * np.pi * w * np.arange(N) / N)
    blocks = rho[1:, 1:].reshape(N, 2, N, 2)
    records = []
    for j in range(N):
        local_density = blocks[j, :, j, :]
        outside = (np.trace(local_density) - np.vdot(spin, local_density @ spin)).real
        records.append(bank.quadratures(ref[j] * local[j], outside))
    return records


def measured_return(counts):
    return sum(quadrature(site) for site in counts) / np.sqrt(N)


def pair_signs(bank, rho, spin):
    # On separately launched single excitations the dimension-ten density is
    # twice the one-occupation block of the balanced Ramsey preparation.
    occupied = 2 * rho[1:, 1:].reshape(N, 2, N, 2)
    records = []
    for j, other in pairwise([*range(N), 0]):
        coherence = 2 * np.vdot(spin, occupied[other, :, j, :] @ spin)
        settings = []
        for sign in (coherence.real, coherence.imag):
            settings.append(
                bank.counts(
                    [(1 + sign) / 4, (1 - sign) / 4, (1 - sign) / 4, (1 + sign) / 4]
                )
            )
        records.append(settings)
    return records


def measured_translation(records):
    total = 0j
    for settings in records:
        signed = [(pp - pm - mp + mm) / SHOTS for pp, pm, mp, mm in settings]
        total += complex(*signed) / 2
    return total


def phase_disk(z, radius):
    if abs(z) <= radius:
        return None
    return float(np.angle(z)), float(np.arcsin(radius / abs(z)))


def local_calibration(bank, turns):
    raw = [bank.quadratures(pair[0]) for pair in turns]
    disks = [phase_disk(quadrature(counts), np.sqrt(2) * RADIUS) for counts in raw]
    if any(d is None for d in disks):
        raise ArithmeticError("Local clock did not resolve the phase")
    return raw, [-d[0] for d in disks], max(d[1] for d in disks)
