"""Two local SWAP-sign readers compare a trace colour and an orthogonal pair."""
import math
from collections import deque
from functools import cache

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.quarks import __main__ as colour
from ..clock_readout import signed_error
from ..row_02.acquisition import histogram, projector

SEEDS = (526221, 526222)
SHOTS = 2**22
COMPARISONS = 8192
STOPS = (0, 1, 3, 7)
TRACE, OTHER = [u.ravel() / math.sqrt(3) for u in (np.eye(3), np.roll(np.eye(3), 1, axis=0))]
GENERATORS = law.generators(*law.port_vectors())


def farthest_path(board):
    """The port map can be reconstructed from address and adjacency records."""
    parent = {0: None}
    depth = {0: 0}
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for b in board.neighbours[a]:
            if b not in parent:
                parent[b] = a
                depth[b] = depth[a] + 1
                queue.append(b)
    eccentricity = max(depth.values())
    endpoint = min(p for p in depth if depth[p] == eccentricity)
    path = []
    while endpoint is not None:
        path.append(endpoint)
        endpoint = parent[endpoint]
    return path[::-1]


@cache
def active_turn(p, q):
    terms = law.seam_terms(GENERATORS[p], GENERATORS[q])
    u = law.seam_unitary(terms, math.sqrt(2))
    return law.kraus(u)[0][:3, :3]


def colour_standards(rng):
    """Four independently paired colour bases give a trace fidelity at launch."""
    result = {}
    for key, ray in (("trace", TRACE), ("traceless", OTHER)):
        counts = colour.measure(projector(ray), colour.AXES, rng)
        result[key] = {"joint_counts": counts, **colour.read_fidelity(counts)}
    return result


def swap_probabilities(vector):
    """Project both local test/ref pairs onto their plus or minus SWAP spaces."""
    psi = vector.reshape(3, 3, 3, 3)
    a, b = psi.swapaxes(0, 2), psi.swapaxes(1, 3)
    both = a.swapaxes(1, 3)
    p = np.zeros((3, 3))  # last outcome at either endpoint detects another sector
    for i, x in enumerate((1, -1)):
        for j, y in enumerate((1, -1)):
            branch = (psi + x*a + y*b + x*y*both) / 4
            p[i, j] = np.vdot(branch, branch).real
    return p


def order_laws(left, right, *, contact=None, coherent=True):
    pair = np.kron(left, right)
    test = pair if contact is None else pair @ contact
    a = np.kron(test @ TRACE, pair @ OTHER)
    b = np.kron(test @ OTHER, pair @ TRACE)
    if not coherent:
        probabilities = (swap_probabilities(a) + swap_probabilities(b)) / 2
        return {"X": probabilities, "Y": probabilities}
    return {key: swap_probabilities((a + phase * b) / math.sqrt(2))
            for key, phase in (("X", 1), ("Y", -1j))}


def read_moments(moments):
    z = complex(*moments)
    radius = math.sqrt(2) * signed_error(SHOTS, COMPARISONS)
    visibility = [max(0.0, abs(z) - radius), min(1.0, abs(z) + radius)]
    if abs(z) <= radius:
        return {"visibility_99": visibility, "phase_99": None}
    angle = np.angle(z)
    err = math.asin(radius / abs(z))
    return {"visibility_99": visibility, "phase_99": [angle - err, angle + err]}


def read_pair(laws, rng):
    records, sampled, expected = {}, [], []
    signs = np.outer([1, -1, 0], [1, -1, 0])
    for key in ("X", "Y"):
        bank = histogram(rng, laws[key], SHOTS)
        records[key] = bank["draws"]
        sampled.append(np.sum(signs * records[key]) / SHOTS)
        expected.append(float(np.sum(signs * laws[key])))
    return {"joint_swap_counts": records, "computed_xy": expected, **read_moments(sampled)}


def booked(code):
    aa, bb, ab = [int(code) >> i & 1 for i in (2, 1, 0)]
    return aa + bb - 2 * ab > 0


def board_release(board, rng, clocks):
    path = farthest_path(board)
    max_distance = len(path) - 1
    distances = sorted({r for r in (1, 2, 3, 4, 8, max_distance) if r <= max_distance})
    endpoints = {0, *(path[r] for r in distances)}
    edges = sorted({tuple(sorted((p, q))) for p in endpoints for q in board.neighbours[p]})
    # All single-port stocks are I/3 in this sector on every prior tape. Generate the
    # three independent raw signs, including matched-stock negatives, for each service.
    p_plus = (1 + law.probability(law.SECTORS[0] / 3, law.SECTORS[0] / 3)) / 2
    signs = rng.binomial(1, p_plus, size=(max(STOPS), len(edges), 3))
    tape = signs @ np.array([4, 2, 1])
    rotations = {p: np.eye(3) for p in endpoints}
    results = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            for r in distances:
                a, b = rotations[0], rotations[path[r]]
                laws = order_laws(a, b)
                reading = read_pair(laws, rng)
                phase = reading["phase_99"]
                if phase is None or not phase[0] <= 0 <= phase[1] or reading["visibility_99"][0] < 0.99:
                    raise ArithmeticError("the matched colour-pair records reject the product-channel prediction")
                row = {"visits": n, "seams": r, "ports": [0, path[r]], **reading}
                if n:
                    elapsed = clocks[str(n)]["elapsed_99"]
                    quotients = [x/t for x in phase for t in elapsed]
                    row["principal_phase_per_clock_radian_99"] = [min(quotients), max(quotients)]
                if n == max(STOPS):
                    # A separate cohort compares the ordinary colour tags in the original
                    # frames. Its visibility can change solely from unequal local turns.
                    ray = np.kron(a, b) @ TRACE
                    counts = colour.measure(projector(ray), colour.AXES, rng)
                    row["fixed_frame_trace"] = {"counts": counts, **colour.read_fidelity(counts)}
                results.append(row)
        if n < max(STOPS):
            for (p, q), code in zip(edges, tape[n], strict=True):
                if booked(code):
                    u = active_turn(p % 12, q % 12)
                    for end in (p, q):
                        if end in rotations:
                            rotations[end] = u @ rotations[end]
    return {"cells": board.cells, "geodesic": path, "distances": distances,
            "booked_edges": edges, "swap_plus_codes_per_sweep": tape.tolist(), "records": results}


def controls(rng):
    # One actual adjacent service, including the branch on which no interaction fires.
    phase = law.THETA
    pulse = np.eye(9) + np.expm1(-1j * phase) * projector(TRACE)
    u = active_turn(0, 1)
    hold = order_laws(np.eye(3), np.eye(3))
    act = order_laws(u, u, contact=pulse)
    weight = (1 / 3) * (1 - (1 / 3)**2)
    all_starts = {key: (1 - weight)*hold[key] + weight*act[key] for key in hold}
    local = read_pair(act, rng)
    if local["phase_99"] is None or not local["phase_99"][0] <= phase <= local["phase_99"][1]:
        raise ArithmeticError("the interaction-sensitive receiver missed the planted contact")
    erased = read_pair(order_laws(u, u, coherent=False), rng)
    if erased["phase_99"] is not None:
        raise ArithmeticError("phase resolved with the order coherence removed")
    return {"contact_angle": phase, "active_fraction": weight,
            "active_contact": local, "all_starts": read_pair(all_starts, rng), "dephased_order": erased}
