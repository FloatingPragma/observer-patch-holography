"""Predict location readings from boundary bits on separate copies.

One repeat uses ten scalar probabilities. A single end can work alone
after calibration, by checking presence once before a later terminal bit.
All linear inverses act directly on detector averages.
"""

import argparse
import json
from math import exp, sqrt

import numpy as np

from . import end_map
from .end_map import ENDS, GRAM, INPUT, NAMES, axes, repeat
from .registration import HERE, digest

PLAN = HERE / "end_forecast.json"
ONE = [f"{i}+" for i in ENDS] + ["H-"] + [f"{i}?" for i in "AEHI"]
HORIZON = 40
LAG = 7
STOPS = 20
ROUND = 2**36


def immediate(table):
    """Outputs in the inferred site order. No timing fit or launch labels."""
    a, f, e, h, i, earlier, wa, we, wh, wi = np.moveaxis(np.asarray(table), -1, 0)
    b = 2 * wa - a
    g = 2 * wh - h
    d = (2 * we - e) + (2 * wi - i) - (2 * wh - earlier)
    c = 1 - (a + b + d + e + f + g + h + i)
    return np.stack([a, b, c, d, e, f, g, h, i], axis=-1)


def powers(u, horizon):
    """Powers of 8U in pairs of real integer arrays."""
    v = 8 * u
    assert np.array_equal(v, np.round(v))
    a, b = [x.astype(int).astype(object) for x in [v.real, v.imag]]
    r, s = np.eye(9, dtype=int).astype(object), np.zeros_like(a)
    out = [(r, s)]
    for _ in range(horizon):
        r, s = a @ r - b @ s, b @ r + a @ s
        out.append((r, s))
    return out


TRI = np.triu_indices(9, k=1)


def flatten(r, s):
    """Real diagonal, upper real and upper imaginary entries."""
    return np.concatenate([r.diagonal(), r[TRI], s[TRI]])


def square(r, s):
    # Conjugate transpose times row.
    x = np.outer(r, s)
    return flatten(np.outer(r, r) + np.outer(s, s), x - x.T)


def delayed(p, i, early, late):
    """Effect numerator at denominator 64**late. An equal pair
    denotes a single terminal read. Otherwise add both histories.
    """
    r, s = (a[i] for a in p[late])
    if early == late:
        return square(r, s)
    a, b = (m[i, i] for m in p[late - early])
    x, y = (m[i] for m in p[early])
    z, w = a * x - b * y, b * x + a * y
    return square(z, w) + square(r - z, s - w)


def schedule(horizon, gap):
    return [(t - d, t) for t in range(horizon + 1) for d in range(min(t, gap) + 1)]


def questions(p, i, horizon, gap):
    identity = flatten(*p[0])
    return np.array(
        [identity * 64**horizon]
        + [delayed(p, i, s, t) * 64 ** (horizon - t) for s, t in schedule(horizon, gap)]
    )


def targets(p):
    return np.array(
        [
            delayed(p, j, t, t) * 64 ** (HORIZON - t)
            for t in range(1, STOPS + 1)
            for j in range(9)
        ]
    )


def inversion(p, i):
    """A floating solve proposes weights. Integer products certify every
    coefficient, including the off-diagonal terms, on any input.
    """
    a = questions(p, i, HORIZON, LAG)
    b = targets(p)
    den = 64**HORIZON
    c = np.linalg.lstsq(
        np.asarray(a.T, dtype=float) / den,
        np.asarray(b.T, dtype=float) / den,
        rcond=None,
    )[0].T
    assert abs(c).max() < 10
    weights = np.rint(ROUND * c).astype(np.int64)
    residual = weights.astype(object) @ a - ROUND * b
    error = max(map(abs, residual.flat))
    assert 18 * error * 10**7 < ROUND * den
    coeff = weights.astype(float) / ROUND
    # In each row of a 9x9 Hermitian matrix an off-diagonal entry
    # is bounded by twice the maximum component error.
    norm2 = max(sum(int(x) ** 2 for x in row[1:]) for row in weights)
    assert norm2 < (36 * ROUND) ** 2
    return coeff, {
        "questions": len(a) - 1,
        "largest_weight_norm": sqrt(norm2) / ROUND,
        "operator_error_bound": 18 * error / (den * ROUND),
    }


def reconstruct(series, coeff):
    counts = np.array(series)
    return (counts @ coeff[:, 1:].T + coeff[:, 0]).reshape(len(counts), STOPS, 9)


def forecast(data):
    tree = end_map.build(data["calibration"])
    u = repeat(tree["layers"])
    p = powers(u, HORIZON)
    short = data["one_repeat"]
    assert short["settings"] == ONE and short["attempts"] == 2**27
    measured = immediate(np.asarray(short["cases"]) / short["attempts"])
    assert measured.shape == (4, STOPS, 9)
    assert np.all(measured.sum(axis=2) == 1)
    long = data["single_receiver"]
    assert long["last"] == HORIZON and long["attempts"] == 2**32
    result = {"five": measured}
    cert = {}
    for name in "AI":
        coeff, cert[name] = inversion(p, NAMES.index(name))
        result[name] = reconstruct(
            np.array(long["yes"][name]) / long["attempts"], coeff
        )
    return tree, result, cert


def freeze():
    data = end_map.read()
    tree, result, _ = forecast(data)
    scale = 100000
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input_sha256": digest(INPUT),
        "positions": tree["integer_positions"],
        "names": NAMES,
        "scale": scale,
        "stops": list(range(1, STOPS + 1)),
        "estimates": {
            name: np.rint(y * scale).astype(int).tolist() for name, y in result.items()
        },
    }


def errors(a, b):
    """Same origin and orthogonal basis. Stops are five writes apart."""
    d = a - b
    return {
        "position": float(np.max(np.linalg.norm(d, axis=-1))),
        "velocity_per_write": float(
            np.max(np.linalg.norm(np.diff(d, axis=-2), axis=-1)) / 5
        ),
    }


def run():
    data = end_map.read()
    tree, result, cert = forecast(data)
    receipt = json.loads((HERE / "end_interior.json").read_bytes())
    assert receipt["forecast_sha256"] == digest(PLAN)
    plan = json.loads(PLAN.read_bytes())
    assert plan["input_sha256"] == digest(INPUT) == receipt["end_sha256"]
    assert receipt["manifest_sha256"] == data["manifest_sha256"]
    assert receipt["names"] == NAMES and receipt["attempts"] == 2**26
    actual = np.array(receipt["counts"]) / receipt["attempts"]
    assert actual.shape == (4, 20, 9) and np.all(actual.sum(axis=2) == 1)
    x = np.array(tree["integer_positions"]) @ np.linalg.cholesky(GRAM)
    charts = {
        team: axes(x, anchors)
        for team, anchors in [("five", "FAHE"), ("A", "AFEH"), ("I", "IHFA")]
    }
    ref = charts["five"]
    estimates = {}
    for team, rates in result.items():
        pinned = np.array(plan["estimates"][team]) / plan["scale"]
        assert np.max(abs(pinned - rates)) < 0.0000051
        here = charts[team]
        rot, shift = end_map.agreement(here, ref)
        assert np.max(abs(here @ rot + shift - ref)) < 1e-10
        motion = rates @ here
        anchor = motion[0] - motion[0].mean(axis=0)
        worst = float(np.max(abs(pinned - actual)))
        # Maximum absolute coefficient sum is nine in the short formula.
        budget = 9 * 0.00045 if team == "five" else 0.0035
        assert worst < budget + 0.00065 + 0.000005
        estimates[team] = {
            **cert.get(team, {}),
            "rotation": rot.tolist(),
            "translation": shift.tolist(),
            "largest_held_error": worst,
            "largest_sum_error": float(abs(rates.sum(axis=2) - 1).max()),
            "free_singular_values": np.linalg.svd(anchor, compute_uv=False).tolist(),
            "free_means": motion[0].tolist(),
            "free_velocities": (np.diff(motion[0], axis=0) / 5).tolist(),
            "against_interior": errors(motion @ rot + shift, actual @ ref),
            "against_five": errors(motion @ rot + shift, result["five"] @ ref),
        }
    # Compare only after constructing the chart and making the predictions.
    angular = json.loads((HERE / "split_compare.json").read_bytes())
    assert angular["manifest_sha256"] == data["manifest_sha256"]
    external = {}
    for team, row in angular["teams"].items():
        other = np.array(row["positions"])
        rot, shift = end_map.agreement(ref, other)
        assert abs(ref @ rot + shift - other).max() < 1e-10
        observed = np.array(row["means"])[1:]
        external[team] = {}
        for cam, values in result.items():
            prediction = (values[0] @ ref) @ rot + shift
            external[team][cam] = errors(prediction, observed)
    # Size of a correction at the matching free stop that an
    # unread measurement would erase on the next copy.
    equal = actual[2] - actual[3]
    joint_risk = 2 * 800 * exp(-2 * 2**27 * (0.00045 - 1e-10) ** 2)
    joint_risk += 2 * 1440 * exp(-2 * 2**32 * ((0.0035 - 1e-7) / 36) ** 2)
    joint_risk += 2 * 720 * exp(-2 * 2**26 * (0.00065 - 1e-10) ** 2)
    return {
        "manifest_sha256": data["manifest_sha256"],
        "forecast_sha256": digest(PLAN),
        "interior_sha256": digest(HERE / "end_interior.json"),
        "angular_sha256": digest(HERE / "split_compare.json"),
        "estimates": estimates,
        "motion_comparison": external,
        "conditional_sampling_bound": joint_risk,
        "pair_at_first_stop": float(np.linalg.norm(equal[0] @ ref)),
        "pair_peak": float(np.max(np.linalg.norm(equal @ ref, axis=1))),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--forecast", action="store_true")
    print(json.dumps(freeze() if cli.parse_args().forecast else run(), indent=1))
