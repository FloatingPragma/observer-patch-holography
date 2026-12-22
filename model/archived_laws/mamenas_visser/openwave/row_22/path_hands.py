"""Phase of one prepared hand per traversed link, measured by a product of local signs."""
import math
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ..row_02.acquisition import histogram, mode_frame
from .colour_clock import SHOTS, farthest_path, read_moments


def sign_law(path, contrast, quadrature, fair):
    """Compute complete local sign probabilities on an all-axial / all-circular superposition."""
    length = len(path) - 1
    diagonals, cross = np.ones((2**length, 2)), np.ones(2**length, complex)
    ev = np.array(list(product((1, -1), repeat=length)))
    for j, station in enumerate(path[1:]):
        p = station % 12
        edge = (p, cell().neighbours[p][0])
        v, c = mode_frame(edge, 1, contrast)
        u = law.seam_kraus(edge, contrast)[1]
        support = np.column_stack((v, c))
        z = 1j if quadrature == "Y" and j == length - 1 else 1
        meters = np.stack([(v + sign * z * c) / math.sqrt(2) for sign in (1, -1)])
        rotations = (u, u.conj().T) if fair else (u,)
        amps = [meters.conj() @ turn @ support for turn in rotations]
        population = np.mean([abs(m)**2 for m in amps], axis=0)
        coherence = np.mean([m[:, 0].conj() * m[:, 1] for m in amps], axis=0)
        slot = (ev[:, j] < 0).astype(int)
        diagonals *= population[slot]
        cross *= coherence[slot]
    weights = (diagonals.sum(axis=1) + 2 * cross.real) / 2
    # Each analyzer has a complement outside the two occupied modes.
    return np.r_[weights, 1 - weights.sum()], np.r_[ev.prod(axis=1), 0]


def paths(board, contrast, rng):
    backbone = farthest_path(board)
    last = min(5, len(backbone) - 1)
    route = backbone[:last + 1]
    arms = {f"length_{r}": route[:r + 1] for r in range(1, last + 1)}
    # Replace the first edge with the other two sides of an internal triangular face.
    detour = sorted((set(board.neighbours[route[0]]) & set(board.neighbours[route[1]])) - set(route))
    if not detour:
        raise ValueError("no unused adjacent vertex for the same-endpoint detour")
    arms["same_endpoints_detour"] = [route[0], detour[0], *route[1:]]
    results = {}
    for name, path in arms.items():
        row = {"path": path}
        for fair in (False, True):
            readings, measured, exact = {}, [], []
            for hand in ("X", "Y"):
                p, weights = sign_law(path, contrast, hand, fair)
                bank = histogram(rng, p, SHOTS)
                readings[hand] = bank["draws"]
                measured.append(weights @ bank["draws"] / SHOTS)
                exact.append(float(weights @ p))
            row["fair_turn" if fair else "directed"] = {
                "parity_counts": readings, "computed_xy": exact, **read_moments(measured)}
        results[name] = row
    calibration = results["length_1"]["directed"]["phase_99"]
    for row in list(results.values())[1:]:
        n = len(row["path"]) - 1
        prediction = [n * t for t in calibration]
        read = row["directed"]["phase_99"]
        if not (max(read[0], prediction[0]) <= min(read[1], prediction[1]) < math.pi):
            raise ArithmeticError("held path phase misses the calibrated per-hand forecast")
        row["forecast_from_one_hand_99"] = prediction
    return results
