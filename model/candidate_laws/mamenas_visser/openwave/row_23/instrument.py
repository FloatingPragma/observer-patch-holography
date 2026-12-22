"""Registered booking, two local clock hands and complete finite Ramsey records."""
from collections import deque
import math

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import (
    analyzers, histogram, mode_frame, projector,
)
from model.candidate_laws.mamenas_visser.openwave.clock_readout import angle_read, signed_error
from model.experiments.mamenas_visser.__main__ import overlap_records

EDGE = (0, 1)
ACTIVE = math.sqrt(2)
SHOTS = 2**42
CAP = 128
LIMIT = 262144
EPS = signed_error(SHOTS, LIMIT)
ARMS = {"native": (1.0, 1.0), "half_probe": (0.5, 1.0), "half_both": (0.5, 0.5)}


def circuit(board):
    """Longest fundamental circuit through the source in the two-root breadth-first forest."""
    queue = deque(EDGE)
    owner = dict(zip(EDGE, EDGE, strict=True))
    parent = dict.fromkeys(EDGE)
    while queue:
        site = queue.popleft()
        for neighbour in sorted(board.neighbours[site]):
            if neighbour not in parent:
                owner[neighbour] = owner[site]
                parent[neighbour] = site
                queue.append(neighbour)

    def trail(site):
        sites = []
        while site is not None:
            sites.append(site)
            site = parent[site]
        return sites

    routes = []
    for a, b in board.seams:
        if (a, b) == EDGE or owner[a] == owner[b]:
            continue
        if owner[a] == EDGE[1]:
            a, b = b, a
        routes.append(tuple([EDGE[0]] + trail(b)[::-1] + trail(a)[:-1]))
    return min(routes, key=lambda r: (-len(r), r))


def commissioning(rng):
    axial, circular = mode_frame(EDGE, 0, ACTIVE)
    inputs = (projector(circular.conj()), projector(axial))
    records = []
    for _ in range(32):
        data = overlap_records(*inputs, rng, 1)
        plus = [data["swap_records"][key]["yes"] for key in ("aa", "bb", "ab")]
        records.append(plus)
        if data["phi_estimate"] == 2:
            break
    eq = overlap_records(inputs[1], inputs[1], rng, 1)
    return {"attempts": records, "armed": records[-1] == [1, 1, 0],
            "equal_marks_plus_counts": [eq["swap_records"][key]["yes"] for key in ("aa", "bb", "ab")]}


def service(setting, factors):
    if factors == ARMS["native"]:
        return law.seam_kraus(EDGE, setting)
    g, d = law.cell_seam_terms(EDGE)
    generator = 1j * law.THETA * (1j * setting * g + setting**2 * d)
    weights = sum(factor * p for factor, p in zip(factors, law.SECTORS, strict=True))
    return law.kraus(expm(weights @ generator))


def optical_word(ops):
    """Restrict actual Kraus columns to the single-excitation chart relative to its vacuum."""
    axial, circ = mode_frame(EDGE, 0, ACTIVE)
    vacuum = (circ.conj(), axial)
    excited = (axial, circ)
    relative = []
    for v, e in zip(vacuum, excited, strict=True):
        phases = []
        for ket in (v, e):
            output = ops[0] @ ket
            phase = np.vdot(ket, output)
            if np.linalg.norm(output - phase * ket) > 1e-12 or np.linalg.norm(ops[1] @ ket) > 1e-12:
                raise ArithmeticError("source basis leaks or leaves the registered optical section")
            phases.append(phase)
        relative.append(phases[1] * phases[0].conjugate())
    if max(abs(abs(w) - 1) for w in relative) > 1e-12 or abs(relative[0] - relative[1]) > 1e-12:
        raise ArithmeticError("two-site phase defect is not scalar on the measured core")
    return np.asarray(relative)


def hand(rng, ops, sector):
    axial, circ = mode_frame(EDGE, sector, ACTIVE)
    out = law.channel(ops, projector((axial + circ) / math.sqrt(2)))
    banks = {}
    for name in ("X", "Y"):
        probs = [law.probability(out, m) for m in analyzers(axial, circ, name)]
        banks[name] = histogram(rng, probs, SHOTS)
    limits = angle_read(banks, LIMIT)
    return {"xy": [banks[k]["draws"] for k in ("X", "Y")], "angle": limits}


def draw(rng, probabilities):
    return histogram(rng, probabilities, SHOTS)["draws"]


def pulse(rng, weights, turns, survival, admission, blocks=1):
    """A stopped comparison against the stored launch; no spatial cutoff is read in flight."""
    timeout = survival**CAP
    indices = np.arange(CAP)
    stop_mass = (1 - survival) * survival**indices
    # Outside the two booked endpoints the retained wave is stationary.
    returns = 1 + (turns[None, :] ** indices[:, None] - 1) @ weights
    z = stop_mass @ returns
    banks = []
    for mean in (z.real, z.imag):
        distribution = [(1 - timeout + mean) / 2, (1 - timeout - mean) / 2, timeout]
        if blocks == 1:
            banks.append(draw(rng, distribution))
        else:
            draws = np.asarray([draw(rng, distribution) for _ in range(blocks)], dtype=object)
            banks.append(draws.sum(axis=0).tolist())
    if not 0 < admission <= 1 + 1e-12:
        raise ValueError("invalid spatial filter")
    rejected = rng.negative_binomial(SHOTS, min(1.0, admission), size=(blocks, 2))
    # A fine odd-channel calibration can attempt more than 2**63 filter enrollments.
    rejected = rejected.sum(axis=0, dtype=object).tolist()
    return {"xy": banks, "filter_rejects_xy": rejected}


def overlap_read(banks, survival):
    signed = [(bank[0] - bank[1]) / sum(bank) for bank in banks["xy"]]
    component_error = signed_error(sum(banks["xy"][0]), LIMIT)
    return complex(*signed), math.sqrt(2) * component_error + survival**CAP


def localized_core(rng, size, distance_bound=None):
    # A uniformly selected vertex is read once in the -/0/+ basis before release.
    source = np.zeros((size, 4))
    source[:, 2] = 1 / size
    source[:2] = 0
    source[0, 0] = source[1, 1] = 1 / size
    counts = np.array(draw(rng, source))
    marks = counts[:, :2].sum(axis=1)
    if marks[2:].any() or not marks[:2].all():
        raise ArithmeticError("the source does not have the declared resolved core")
    tail_upper = -math.expm1(math.log(0.01 / LIMIT) / int(marks.sum()))
    distance_bound = size / 2 if distance_bound is None else distance_bound
    upper = math.sqrt(0.25 + tail_upper * distance_bound**2)
    return {"site_by_spin": counts.tolist(), "radius_99": [0.5, upper]}


def full_board_core(rng, board):
    distance = dict.fromkeys(EDGE, 0)
    queue = deque(EDGE)
    while queue:
        site = queue.popleft()
        for neighbour in board.neighbours[site]:
            if neighbour not in distance:
                distance[neighbour] = distance[site] + 1
                queue.append(neighbour)
    if len(distance) != board.n:
        raise ArithmeticError("core survey misses a component")
    bound = 0.5 + max(distance.values())
    return {"max_midpoint_distance": bound, **localized_core(rng, board.n, bound)}


def cutoff_meter(rng, size, order):
    sites = np.arange(size)
    wave = np.exp(2j * np.pi * order * sites / size) / math.sqrt(size)
    remote = np.vdot(wave, np.roll(wave, -1))
    records = [draw(rng, [(1 + m) / 2, (1 - m) / 2]) for m in (remote.real, remote.imag)]
    z = complex(*[(x[0] - x[1]) / SHOTS for x in records])
    error = math.asin(math.sqrt(2) * EPS / abs(z))
    phase = abs(np.angle(z))
    k = [2 * math.sin(max(0, phase - error) / 2),
         2 * math.sin(min(math.pi, phase + error) / 2)]
    return {"one_link_xy": records, "k_99": k}


def spatial_probe(size, shell, parity, held):
    vec = np.zeros(size)
    a, b = (size - 1, 2) if held else (0, 1)
    vec[a], vec[b] = 1 / math.sqrt(2), parity / math.sqrt(2)
    numbers = np.rint(np.fft.fftfreq(size) * size).astype(int)
    probe = np.fft.ifft(np.fft.fft(vec) * (abs(numbers) <= shell))
    admission = np.vdot(probe, probe).real
    if admission < 1e-15:
        return 0.0, np.zeros(2)
    return admission, abs(probe[:2])**2 / admission
