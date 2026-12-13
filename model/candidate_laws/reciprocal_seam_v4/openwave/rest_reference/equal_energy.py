"""Two separated upper signals, equal total sine energy and a nonzero beat."""

from hashlib import sha256
import json
from math import acos, asin, sin, sqrt

import numpy as np

from . import pair_inertia as pair
from ...research.free_records.box import cli

A = acos(1 / 8) / 2
X = acos(29 / 63) / 2
MOMENTA = (A, A + X, A - X)
Z = np.array([1, -1, 1j, -1j])


def mode(p, high):
    x = np.arange(5)
    sign = -1 if high else 1
    d = sin(p) / sqrt(1 + sin(p) ** 2)
    v = np.exp(1j * p * x) * sign ** (x % 2) * np.sqrt(1 + sign * d * (-1) ** x)
    return v / np.linalg.norm(v)


def joint(a, b, step):
    launch = a[:, None] + b[:, None] * Z
    norms = (abs(launch) ** 2).sum(0)
    assert min(norms) > 0 and abs(norms.sum() - 8) < 1e-13
    flight = launch / np.sqrt(norms)
    end = step @ flight
    # Both central, both displaced by one cell at launch, both central at arrival.
    rates = abs(np.stack([flight[12], flight[24], end[12]])) ** 2
    h, s, t = (rates * norms) @ Z.conj() / 4
    assert abs(s / h - 1) < 1e-13
    assert abs(abs(t / h) - 1) < 1e-13
    # Independent preparation with a distinct marker on each arm. Orthogonal
    # marker records make the squared normalization two at every setting.
    marked = np.stack([a, b], axis=1) / sqrt(2)
    marked_rates = (
        abs(np.stack([marked[12], marked[24], (step @ marked)[12]])) ** 2
    ).sum(axis=1)
    return dict(
        norm_squared=norms.tolist(),
        rates=rates.tolist(),
        marked=dict(norm_squared=2, rates_per_setting=marked_rates.tolist(), beat=None),
        visibility=float(min(abs(h), abs(t))),
        relative_translation=float(np.angle(s / h)),
        relative_phase=float(-np.angle(t / h)),
    )


def branch(high):
    step = pair.gap.inertia.sweep(np.eye(5, dtype=complex), [(i,) for i in range(5)], 5)
    circuit = np.kron(step, step)
    a, b, c = [mode(p, high) for p in MOMENTA]
    split = np.kron(b, c)
    signal = joint(np.kron(a, a), split, circuit)
    control = joint(split, np.kron(c, b), circuit)
    assert abs(control["relative_phase"]) < 1e-13
    # Fresh one-window calibration on each of the three assigned momenta.
    modes = [pair.meter(1, 2 * p, high) for p in MOMENTA]
    p = [np.angle(complex(*r["cell"])) / 2 for r in modes]
    totals = []
    for i, j in [(0, 0), (1, 2)]:
        totals.append(
            dict(
                K=float(2 * (p[i] + p[j])),
                P=2 * (sin(p[i]) + sin(p[j])),
                magnitude=2 * sum(sqrt(1 + sin(p[k]) ** 2) for k in (i, j)),
                phase=modes[i]["phase"] + modes[j]["phase"],
            )
        )
    left, right = totals
    for row in totals:
        assert abs(row["K"] - 4 * A) < 1e-13
        assert abs(row["magnitude"] - sqrt(23)) < 1e-13
    assert abs(right["phase"] - left["phase"] - signal["relative_phase"]) < 1e-13
    assert abs(signal["relative_phase"]) > 0.27
    return dict(modes=modes, totals=totals, signal=signal, control=control)


def read(mounted=False):
    if mounted:
        raise ValueError("Use the deposited guide")
    path = pair.gap.guide.HERE
    route = (path / "guide.json").read_bytes()
    doc = json.loads(route)
    identity = (path / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(identity).hexdigest() == doc["manifest_sha256"] == pair.gap.guide.PIN
    schedule = pair.gap.guide.schedule(doc["source_offsets"], doc["priorities"])
    assert schedule == doc["schedule"] and schedule["sweep_counts"] == 7
    assert schedule["first_parity"] == 0
    lower, upper = branch(False), branch(True)
    delta_p = sqrt(46) / 3 - sqrt(7)
    for experiment in (lower, upper):
        left, right = experiment["totals"]
        assert abs(right["P"] - left["P"] - delta_p) < 1e-13
    # A common drift times delta_p would give identical multipliers.
    gap = lower["signal"]["relative_phase"] - upper["signal"]["relative_phase"]
    assert 0.54 < gap < 0.55
    eps, eta = 1e-5, 1e-6
    visibility = min(
        b[k]["visibility"] for b in (lower, upper) for k in ("signal", "control")
    )
    phase_error = 2 * asin((2 * eps + eta) / visibility)
    assert phase_error < 0.004
    return dict(
        release=json.loads(identity)["release"],
        manifest_sha256=doc["manifest_sha256"],
        guide_sha256=sha256(route).hexdigest(),
        starts=[pair.LEFT, pair.RIGHT],
        holders=[doc["source_offsets"][i : i + 5] for i in (pair.LEFT, pair.RIGHT)],
        p=list(MOMENTA),
        lower=lower,
        upper=upper,
        common_sine_momentum_change=delta_p,
        phase_difference=gap,
        probability_error=eps,
        norm_squared_error=eta,
        phase_error=phase_error,
    )


if __name__ == "__main__":
    cli(read, __file__)
