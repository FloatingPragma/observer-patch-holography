"""Synchronize two physically disjoint signs with a held coherent return."""

import json
from hashlib import sha256
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np

from ..scatter import delivery, echo, path, phase, radii

TRIALS = 1 << 22
SEED = 202612171347
EPS = sqrt(log(2 * 1000 / 1e-6) / (2 * TRIALS))
BANKS = (slice(0, 4), slice(4, 8))
SLOTS = ("AC", "XZ")
PILOT = echo.COMPLEMENT[1]
STOPS = {
    "open": (),
    "left": (echo.LEFT,),
    "right": (echo.RIGHT,),
    "both": (echo.LEFT, echo.RIGHT),
    "parallel": (phase.LINKS,),
    "double_left": (echo.LEFT, echo.LEFT),
}


def close(a, b):
    delivery.close(np.asarray(a), np.asarray(b), 2e-11)


def get_code(seq):
    code = echo.basis(echo.COMPLEMENT)
    at = echo.strip(seq) @ code
    j = np.stack([sqrt(2) * at[s] for s in BANKS])
    for k, side in enumerate((echo.LEFT, echo.RIGHT)):
        close(j[k].conj().T @ j[k], np.eye(3))
        g = phase.gen(side) - phase.E * phase.I
        close(g[BANKS[k], BANKS[k]] @ j[k], 2 * phase.K * j[k] @ echo.ACTIVE)
        close(g[BANKS[1 - k]], 0)
    return at


def draws(rng, weights):
    weights = np.array(weights)
    close(weights.sum(), 1)
    x = rng.multinomial(TRIALS, (weights / weights.sum()).ravel()).reshape(
        weights.shape
    )
    assert np.max(abs(x / TRIALS - weights)) <= EPS
    return x


def angular(rng, signal):
    # Final Z, or one AC and one XZ visit before Z. Outside counts as zero.
    tape = []
    for gate in (phase.I, echo.pulse((2, 4))):
        p = (abs(gate @ signal) ** 2).mean(axis=1)
        tape.append(draws(rng, p))
    x = np.array(tape)[:, 2:6].reshape(2, 2, 2)
    re, im = (x[:, :, 0] - x[:, :, 1]) / TRIALS
    return np.array(tape).tolist(), re + 1j * im


def station(rng, seq):
    at = get_code(seq)
    back = echo.strip(phase.reverse(seq))
    # The source register is sealed during transport and compared afterwards.
    shared = draws(
        rng,
        np.stack([(abs(at[s]) ** 2).sum(axis=0) * np.diag(echo.RHO) for s in BANKS]),
    )
    gap = np.log(2 * shared[:, 2] / shared[:, :2].sum(axis=1))
    pilot = echo.strip(seq) @ echo.strip(echo.coherent(PILOT))[:, PILOT[0]]
    close(pilot, (at[:, 2] - 1j * at[:, 1]) / sqrt(2))
    stops = {}
    for name, layers in STOPS.items():
        u = phase.I
        for layer in layers:
            u = echo.pulse(layer) @ u
        tape, z = angular(rng, u @ pilot[:, None])
        if name == "open":
            anchor = z
            assert abs(z).min() > 0.24
        ratio = z / anchor
        angles = -np.angle(ratio)
        target = float(0.5 * (1 + np.cos(angles[0] - angles[1])))
        # Independent copy. Neither arm recorded during the exposure.
        end = back @ u @ at
        probs = (abs(end) ** 2) @ np.diag(echo.RHO)
        audit = draws(rng, probs)
        expected = 2 * float(probs[:4].sum())
        ideal_angle = (pi / 2) * np.array(
            [
                int(name == "parallel") + layers.count(side)
                for side in (echo.LEFT, echo.RIGHT)
            ]
        )
        close(expected, 0.5 * (1 + np.cos(np.diff(ideal_angle)[0])))
        assert abs(np.exp(1j * (angles - ideal_angle)) - 1).max() < 0.04
        stops[name] = {
            "Z_then_rotated_counts": tape,
            "re": z.real.tolist(),
            "im": z.imag.tolist(),
            "phase_principal": angles.tolist(),
            "return_prediction_given_active": target,
            "held_sharp": audit.tolist(),
            "held_DBAC_fraction": float(audit[:4].sum() / TRIALS),
            "exact_DBAC_fraction": round(expected / 2, 10),
        }
    mixed, z = angular(rng, at[:, 1:])
    assert abs(z).max() < 2 * sqrt(2) * EPS
    s = np.array(stops["both"]["phase_principal"]) / gap
    return {
        "sharp_weights_by_bank": shared.tolist(),
        "gap": gap.tolist(),
        "step": s.tolist(),
        "stops": stops,
        "lost_pilot_coherence": mixed,
    }


def tolman(reg, cells, err):
    raw = Path(radii.__file__).with_name("redistribution.json").read_bytes()
    reference = json.loads(raw)
    assert (
        reg["manifest"] == reference["manifest"]
        and reg["extract"] == reference["extract"]
    )
    for name, routes in reference["words"].items():
        assert tuple(routes) == radii.ROUTES[name]
    base, shift = [x["local"] for x in reference["clocks"]["cells"]]
    lapse = [shift[0] / base[2], shift[2] / base[0]]
    clocks = {}
    for j, tag in enumerate(SLOTS):
        low, high = [cells[key]["gap"][j] for key in ("centre", "plus")]
        proper = [
            (high - err) / (low + err) / lapse[1],
            (high + err) / (low - err) / lapse[0],
        ]
        assert proper[0] > 1
        clocks[tag] = {
            "proper_gap_ratio": proper,
            "proper_duration_ratio_at_common_action": [1 / proper[1], 1 / proper[0]],
        }
    return {"clock_sha256": sha256(raw).hexdigest(), "lapse": lapse, "stations": clocks}


def run():
    reg = delivery.check()
    rng = np.random.default_rng(SEED)
    cells = {name: station(rng, seq) for name, seq in radii.BALANCED.items()}
    # Six sharp return banks and one admission bank. Two settings per pilot.
    ready = len(cells) * TRIALS * 3 * (len(STOPS) + 1)
    # D/B and blank preparations have one half success. The coherent pilot
    # uses a sharp site and a unitary. The incoherent control uses X launches.
    prep = len(cells) * TRIALS * (len(STOPS) + 3)
    a = 2 * asin(2 * sqrt(2) * EPS / 0.25)
    b = log((1 + 4 * EPS) / (1 - 8 * EPS))
    return {
        "tolman": tolman(reg, cells, b),
        "seed": SEED,
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "per_bank": TRIALS,
        "ready": ready,
        "sharp_launch_misses": int(rng.negative_binomial(prep, 0.5)),
        "stock_misses": [
            int(rng.negative_binomial(ready, min(row[-1], 1.0)))
            for row in path.hardware()[2]
        ],
        "frequency_error": EPS,
        "phase_error": a,
        "gap_error": b,
        "step_error": (a + pi / 2 * b / log(2)) / (log(2) - b),
        "cells": cells,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
