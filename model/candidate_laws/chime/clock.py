"""Sign questions, Fisher ruler, paired tally and independent likelihood trials."""

from __future__ import annotations

import base64
import hashlib
import json

import numpy as np

from . import ports

SLOTS = (0, 1, 8)
SHOTS = 1 << 18
COUPLES = 1 << 16
OBSERVERS = 20
PAIRS = tuple((i, i + 1) for i in range(0, OBSERVERS, 2))


def _prepare(reports):
    """Marginalize a uniform slot and its Ramsey click before asking the sign."""
    rho = np.zeros((2, 2), complex)
    for p, angle in zip(SLOTS, reports, strict=True):
        w = ports.signal(p, angle)
        rho += (
            w * ports.Q[p, 3:, 3:] + (1 - w) * ports.Q[ports.OPPOSITE[p], 3:, 3:]
        ) / 3
    return rho


def _unit(x):
    length = np.linalg.norm(x)
    return x / length if length else np.array([1.0, 0.0, 0.0])


def _ask(rho, n):
    """Compile a doublet analyser from the declared native drive."""
    initial = ports.M[0]
    axis = np.cross(initial, n)
    theta = np.arctan2(np.linalg.norm(axis), initial @ n)
    if np.linalg.norm(axis) < 1e-14:
        axis = np.cross(initial, [1, 0, 0])
    turn = ports.drive(theta * (ports.M @ _unit(axis)) / 4)[3:, 3:]
    ray = turn @ ports.Q[0, 3:, 3:] @ turn.conj().T
    yes, no = ports.sharp_record([ray, np.eye(2) - ray], rho)
    return float(yes.trace().real)


def _extrema(u, v):
    # (1+n.u)/(1+n.v) = lambda. At tangency n is parallel to u - lambda v.
    a = 1 - v @ v
    b = 1 - u @ v
    root = np.sqrt(max(0.0, b * b - a * (1 - u @ u)))
    return [_unit(u - (b + root) / a * v), _unit((b - root) / a * v - u)]


def _tomography(raw):
    u = 2 * np.array(raw["xyz_plus"]) / raw["shots"] - 1
    if u.shape != (OBSERVERS, 3) or not np.all((u * u).sum(axis=1) < 1):
        raise ValueError("three interior sign means required per observer")
    return u


def _pack(rng, states, u):
    # Four independent bits per couple. The centre calibrates a separate run at cell 0.
    rows = []
    for rho, n in zip(
        states + [np.eye(2) / 2], [*map(_unit, u), np.eye(3)[0]], strict=True
    ):
        p = _ask(rho, n)
        bits = rng.random((COUPLES, 4)) < [p, p, 0.5, 0.5]
        rows.append(np.packbits(bits).tobytes())
    return base64.b64encode(b"".join(rows)).decode("ascii")


def _ticks(bits):
    # Tallies differ by delta. A tick clears both tallies before the next couple.
    delta = ticks = 0
    differs = bits[:, 0] != bits[:, 1]
    steps = bits[:, 2].astype(int) - bits[:, 3]
    for step, distinct in zip(steps.tolist(), differs.tolist(), strict=True):
        delta += step
        if distinct or delta == 0:
            delta = 0
            ticks += 1
    return ticks, int(differs.sum())


def _clock(raw, u):
    n = raw["couples"]
    payload = base64.b64decode(raw["clock_bits"], validate=True)
    bits = np.unpackbits(np.frombuffer(payload, np.uint8)).reshape(OBSERVERS + 1, n, 4)
    counts = np.array([_ticks(row) for row in bits])
    if not np.all(counts[-1]):
        raise ValueError("centre calibration failed")
    paired, mismatch = (counts[:-1] / counts[-1]).T
    lapse = np.sqrt(1 - (u * u).sum(axis=1))
    var_lapse = ((1 - u * u) * u * u).sum(axis=1) / (raw["shots"] * lapse**2)
    # Asymptotic renewal variance of a tally rate, per n couples, is (1-rate)/n.
    centre = np.sqrt(0.5)
    se = np.sqrt(
        var_lapse + (1 - centre * lapse + lapse**2 * (1 - centre)) / (n * centre**2)
    )
    d = 0.5 * lapse**2
    other_se = np.sqrt(
        4 * lapse**2 * var_lapse + (d * (1 - d) + 0.25 * lapse**4) / (0.25 * n)
    )
    return dict(
        ticks_and_mismatches=counts.tolist(),
        predicted=lapse.tolist(),
        paired=paired.tolist(),
        mismatch=mismatch.tolist(),
        paired_se=se.tolist(),
        mismatch_se=other_se.tolist(),
        max_abs_z=float(max(abs(paired - lapse) / se)),
        paired_rmse=float(np.sqrt(np.mean((paired - lapse) ** 2))),
        mismatch_rmse_vs_lapse=float(np.sqrt(np.mean((mismatch - lapse) ** 2))),
        mismatch_rmse_vs_square=float(np.sqrt(np.mean((mismatch - lapse**2) ** 2))),
    )


def _distance(u, v, counts, shots):
    a, b, c = 1 - u @ u, 1 - v @ v, 1 - u @ v
    prediction = np.arccosh(max(1.0, c / np.sqrt(a * b)))
    plus = np.array(counts) / shots
    if np.any(plus <= 0):
        raise ValueError("unresolved likelihood ratio")
    log_ratios = np.log(plus[0] / plus[1])
    observed = 0.5 * (log_ratios[0] - log_ratios[1])
    # Different copies for each optimizing direction. First-order uncertainty.
    train = 0.0
    if prediction > 1e-10:
        du = (u / a - v / c) / np.tanh(prediction)
        dv = (v / b - u / c) / np.tanh(prediction)
        train = ((1 - u * u) @ du**2 + (1 - v * v) @ dv**2) / shots
    se = np.sqrt(train + np.sum((1 - plus) / plus) / (4 * shots))
    return dict(predicted=float(prediction), measured=float(observed), se=float(se))


def decode(raw):
    """Use only local sign counts and the two clock words. No field or gate data."""
    u = _tomography(raw)
    distances = [
        _distance(u[i], u[j], counts, raw["shots"])
        for (i, j), counts in zip(PAIRS, raw["likelihood_plus"], strict=True)
    ]
    errors = np.array([x["measured"] - x["predicted"] for x in distances])
    return dict(
        u=u.tolist(),
        fisher=[np.linalg.inv(np.eye(3) - np.outer(x, x)).tolist() for x in u],
        clock=_clock(raw, u),
        likelihood=distances,
        likelihood_rmse=float(np.sqrt(np.mean(errors**2))),
        likelihood_max_abs_z=float(max(abs(errors) / [x["se"] for x in distances])),
    )


def audit(log, gates):
    """Simulated continuations conditioned on the last recorded noisy gateway answers."""
    gates = np.asarray(gates, dtype="<f8")
    if gates.shape != (len(log["faces"]), 3) or not np.isfinite(gates).all():
        raise ValueError("three finite oriented reports per cell required")
    states = [_prepare(row) for row in gates[:OBSERVERS]]
    seed = [20261218, log["level"], log["seed"], 71]
    rng = np.random.Generator(np.random.PCG64(seed))

    def count(rho, n):
        return int(rng.binomial(SHOTS, _ask(rho, n)))

    raw = dict(
        seed=seed,
        level=log["level"],
        source=log["records_sha256"],
        gate_sha256=hashlib.sha256(gates.tobytes()).hexdigest(),
        reports=gates[:OBSERVERS].tolist(),
        shots=SHOTS,
        couples=COUPLES,
        xyz_plus=[[count(rho, n) for n in np.eye(3)] for rho in states],
    )
    u = _tomography(raw)
    raw["clock_bits"] = _pack(rng, states, u)
    raw["likelihood_plus"] = [
        [[count(states[k], n) for n in _extrema(u[i], u[j])] for k in (i, j)]
        for i, j in PAIRS
    ]
    return {"raw": raw, "analysis": decode(raw)}


if __name__ == "__main__":
    import sys

    # Pipe one saved raw packet to replay the clock and ruler offline.
    print(json.dumps(decode(json.load(sys.stdin)), allow_nan=False, indent=2))
