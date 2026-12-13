"""Two charge questions per trial resolve six stationary contributions on a triple."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ..consensus import lapse
from ..row_02 import launch_floor
from .beat import multipliers

ROOT = Path(__file__).resolve().parents[1]
ERROR = 0.00001
# Allow this error on each measured joint rate and on each calibration entry.
BUDGET = 2 * ERROR + 2 * (0.17**10 + 1e-10)


def duration(meter, n):
    """Reconstruct the independent matched-count detector on the six arrangements."""
    bank = np.asarray(meter["yes"]) * meter["scale"] / n
    matrix = np.diag(bank[:6]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        mid = (bank[i] + bank[j]) / 2
        matrix[i, j] = complex(bank[6 + 2 * k] - mid, mid - bank[7 + 2 * k])
        matrix[j, i] = matrix[i, j].conjugate()
    return matrix


def histories(s):
    """Return effects on input copies before either charge question."""
    eye = np.eye(6)
    yes = np.diag((np.array(s.words)[:, 0] == 5).astype(float))

    def joint(first, n):
        gate = np.column_stack([s.evolve(n, v) for v in eye])
        accept = yes @ gate @ first
        return accept.conj().T @ accept

    miss = eye - yes
    return np.stack([eye, yes, joint(yes, 7), *[joint(miss, n) for n in (7, 8, 9, 5)]])


def diagonal(effects, v):
    return np.diagonal(v.conj().T @ effects @ v, axis1=-2, axis2=-1).real


def control(response, prices):
    # Panel 06. Among even modes, match the lowest one's marginal with
    # an incoherent mixture of the other two, recording which leaf on a copy.
    a, b, c = response[1, :3]
    w = (c - a) / (c - b)
    assert 0 < w < 1
    diff = np.array([-1.0, w, 1 - w, 0, 0, 0])
    assert abs(response[1] @ diff) < 1e-12
    return dict(
        middle_fraction=float(w),
        lower_at_A=float(a),
        no_then_yes_at_8=float(response[4, 0]),
        mixture_no_then_yes_at_8=float(response[4, 0] + response[4] @ diff),
        duration_difference=float(prices @ diff),
    )


def panel(t, line, meter, n, example):
    s, _ = launch_floor.setup(t)
    _, u, d = lapse.visits(s)
    phases, rays = multipliers(u)
    order = np.argsort(np.argsort(line["even_phase"] + line["odd_phase"]))
    v = rays[:, order]
    assert np.max(abs(phases[order] - (line["even_phase"] + line["odd_phase"]))) < 1e-11
    assert np.linalg.norm(v.conj().T @ v - np.eye(6)) < 1e-11
    prices = diagonal(duration(meter, n), v)
    radius = meter["operator_radius"]
    assert np.max(abs(prices - diagonal(d, v))) < radius
    assert all(np.min(np.diff(z)) > 2 * radius for z in (prices[:3], prices[3:]))
    assert prices[3] - prices[0] > 2 * radius

    effects = histories(s)
    response = diagonal(effects, v)
    inv = np.linalg.inv(response[:6])
    excess = prices - prices[0]
    rows = inv[:, 1:]
    gain = float(np.linalg.norm(rows, np.inf))
    assert gain * 6 * ERROR < 1
    energy_gain = float(np.linalg.norm(excess @ rows, 1))
    held_gain = float(np.linalg.norm(response[6] @ rows, 1))
    # Sample the initial age by a blind delay, leaving both questions
    # on this same copy. All rates below are exact-model predictions.
    avg = np.zeros_like(effects)
    for weight in lapse.blind()[::-1]:
        avg = u.conj().T @ avg @ u + weight * effects
    pair = [s.words.index(w) for w in ((5, 4, 0), (4, 0, 5))]
    a, b = np.eye(6)[pair]
    inputs = dict(
        sharp=s.launch(),
        correlated=(a + 1j * b) / np.sqrt(2),
        passive_low=v[:, 0],
        odd_low=v[:, 3],
    )
    readings = {}
    for name, state in inputs.items():
        y = diagonal(avg, state[:, None]).ravel()
        z = inv @ y[:6]
        assert np.max(abs(z - abs(v.conj().T @ state) ** 2)) < gain * BUDGET
        assert abs(response[6] @ z - y[6]) < (1 + held_gain) * BUDGET
        readings[name] = dict(
            rates=y[1:6].tolist(),
            populations=z.tolist(),
            excess=float(excess @ z),
            predicted_at_5=float(response[6] @ z),
            read_at_5=float(y[6]),
        )
    return dict(
        setting={
            k: t[k] for k in ("charge_A", "write_AH", "birth_first", "gate_reference")
        },
        response=response[1:].tolist(),
        duration_per_count=prices.tolist(),
        duration_radius=radius,
        low_duration_gap=float(excess[3]),
        phase_gap_per_sweep=line["gap"],
        gain=[gain, energy_gain, held_gain],
        excess_radius=2 * radius + energy_gain * BUDGET + 1e-9,
        held_radius=(1 + held_gain) * BUDGET + 1e-9,
        trials=readings,
        indistinguishable_if_marked=control(response, prices) if example else None,
    )


def read():
    paths = (
        "slice202/long_13952.json",
        "rest_reference/beat.json",
        "consensus/lapse.json",
    )
    raw = {p: (ROOT / p).read_bytes() for p in paths}
    src, lines, costs = map(json.loads, raw.values())
    hashes = {p: sha256(data).hexdigest() for p, data in raw.items()}
    for p in paths[:2]:
        assert costs["inputs"][Path(p).name] == hashes[p]
    digest = src["manifest_sha256"]
    assert digest == costs["level_202_manifest"] == lines["manifest_sha256"]
    return dict(
        release=lines["release"],
        run=src["run"],
        manifest_sha256=digest,
        inputs=hashes,
        rates=["yes", "yes_yes_7", "no_yes_7", "no_yes_8", "no_yes_9"],
        per_rate_error=ERROR,
        duration_units="radians per continuing count of A",
        panels={
            key: panel(
                t,
                lines["panels"][key],
                costs["panels"][key],
                costs["runs_per_setting"],
                key == "panel_06",
            )
            for key, t in sorted(src["panels"].items())
        },
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    report = read()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(report, indent=2) + "\n")
    check(report, json.loads(path.read_bytes()))
    print(path.name, "verified")
