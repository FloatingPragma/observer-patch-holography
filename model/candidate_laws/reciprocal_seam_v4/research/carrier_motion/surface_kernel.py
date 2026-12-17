"""Predict the two-mark comparison from the angular reports of one arm."""

import json
from math import pi

import numpy as np

from . import inside_sky, sky_pulses
from .registration import HERE, digest

RECORDS = HERE / "angular_records.npz"
META = HERE / "angular_records.json"
COLLISIONS = HERE / "collision_source.json"
FREQUENCIES = (0, 1, 3, 7)


def integrate(answers, weights):
    # Retain only single-arm frequencies and quadrature weights.
    # There is no list of fitted directions or body coordinates here.
    u = 2 * answers[:, :, 1] / answers.sum(axis=2)
    assert np.min(u) > 0
    inv = 1 / u
    q = 1 / np.sqrt((inv * inv) @ weights)
    g = inv * q[:, None]
    w = g * np.sqrt(weights)
    logg = np.log(g)
    total = w @ w.T
    a = w * logg
    b = a * logg
    mean = (a @ w.T - w @ a.T) / total
    variance = (b @ w.T + w @ b.T - 2 * a @ a.T) / total - mean**2
    d2 = 3 * variance
    assert d2.min() > -1e-12
    distance = np.sqrt(np.maximum(d2, 0))
    response = {}
    for f in FREQUENCIES:
        spectral = w * np.exp(1j * f * logg)
        response[f] = spectral @ spectral.conj().T
    return q, distance, response


def factor(d, omega):
    # Continuous at omega=0 and at coincident points.
    h = np.ones_like(d)
    np.divide(d, np.sinh(d), out=h, where=d != 0)
    return h * np.sinc(omega * d / pi)


def benchmark(raw, meta, index):
    # These records open only after computing the angular result.
    slots = [raw["settings"].index(s) for s in meta["stops"]]
    panel = raw["trials"][0] if index == 0 else raw["filtered"]
    x = np.array(panel["joint"])[np.ix_(slots, slots)]
    keys = raw["masks"]
    pairs = x[:, :, [keys.index(j) for j in (3, 5, 6, 9, 10, 12)]].sum(axis=-1)
    alternating = x[:, :, keys.index(5)] + x[:, :, keys.index(10)]
    p = alternating / pairs
    q = 4 * np.sqrt(p.diagonal())
    d = np.arccosh(np.maximum(1, 16 * p / np.outer(q, q)))
    return q, d, p


def pulse(answers, weights):
    # Apply the existing log-window detector to the profiles of the
    # first and last terminal comparisons. No coordinates or pair data.
    a = answers[[0, -1]]
    u = 2 * a[:, :, 1] / a.sum(axis=2)
    return sky_pulses.ordered(weights, u, [(0, 1)])[0]


def run():
    meta = json.loads(META.read_bytes())
    assert digest(RECORDS) == meta["records_sha256"]
    tables = []
    with np.load(RECORDS, allow_pickle=False) as z:
        for n in meta["orders"]:
            # Gauss-Legendre latitude with 2n uniform longitudes.
            weights = np.repeat(np.polynomial.legendre.leggauss(n)[1] / (4 * n), 2 * n)
            assert abs(weights.sum() - 1) < 1e-12
            signals = z[str(n)].astype(float)
            assert signals.sum(axis=-1).max() < meta["grid"]
            views = [integrate(a, weights) for a in signals]
            tables.append((n, views))
    # Control preserves the distribution of readings on every input and
    # every latitude. Change only the matching of the last angular tape.
    broken = signals[0].copy()
    broken[-1] = np.roll(broken[-1].reshape(n, 2 * n, 2), n, axis=1).reshape(-1, 2)
    wrong = integrate(broken, weights)
    pulses = [pulse(s, weights) for s in [*signals, broken]]
    raw = json.loads(COLLISIONS.read_bytes())
    assert raw["manifest_sha256"] == meta["manifest_sha256"]
    assert raw["apparatus_sha256"] == meta["links_sha256"]
    observed = [benchmark(raw, meta, i) for i in (0, 1)]
    errors = []
    for order, views in tables:
        result = {"settings": 2 * order * order, "charts": []}
        for (q, d, response), (qm, dm, p) in zip(views, observed, strict=True):
            prediction = np.outer(q, q) * np.cosh(d) / 16
            result["charts"].append(
                {
                    "q_error": float(abs(q - qm).max()),
                    "conditional_pair_error": float(abs(prediction - p).max()),
                    "cosh_error": float(abs(np.cosh(d) - np.cosh(dm)).max()),
                    "spectral_errors": [
                        float(abs(response[f] - factor(dm, f)).max())
                        for f in FREQUENCIES
                    ],
                }
            )
        result["across_centres"] = float(
            abs(np.cosh(views[0][1]) - np.cosh(views[1][1])).max()
        )
        errors.append(result)
    q0, _d0, _ = tables[-1][1][0]
    bad = np.outer(wrong[0], wrong[0]) * np.cosh(wrong[1]) / 16
    miss = abs(bad - observed[0][2])[-1]
    pulse_checks = []
    for i, (q, d, _) in enumerate(observed):
        predicted = inside_sky.analytic(
            sky_pulses.TIMES, sky_pulses.WIDTH, q[0], q[-1], d[0, -1]
        )
        pulse_checks.append(
            {
                "peak": float(abs(predicted).max()),
                "max_error": float(abs(predicted - pulses[i]).max()),
            }
        )
        if i == 0:
            pulse_checks[0]["wrong_azimuth_error"] = float(
                abs(predicted - pulses[-1]).max()
            )
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "angular_sha256": digest(META),
        "pair_sha256": digest(COLLISIONS),
        "frequencies": FREQUENCIES,
        "different_pairs_per_chart": len(q0) * (len(q0) - 1) // 2,
        "errors": errors,
        "current_windows": {
            "settings": [meta["stops"][0], meta["stops"][-1]],
            "lags": len(sky_pulses.TIMES),
            "comparisons": pulse_checks,
        },
        "mispaired_azimuth": {
            "last": meta["stops"][-1],
            "other": meta["stops"][int(miss.argmax())],
            "max_q_change": float(abs(q0 - wrong[0]).max()),
            "max_conditional_error": float(miss.max()),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
