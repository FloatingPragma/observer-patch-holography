"""Station-only aperture calibration for the v5 follow-up panel's signed products."""

import argparse
import hashlib
import json
from fractions import Fraction
from math import asin, pi, sqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx

from . import experiment, panel

HERE = Path(__file__).parent
START = 37 / 50
Z = np.array([sum(a * a for a in rep) for rep in panel.REPS]) / 256
NODES, WEIGHTS, EXACT = panel.design()
P = np.array(EXACT, float)
ORBIT = (np.sum(NODES**2, axis=1)[:, None] == Z).argmax(axis=1)
A, C, B = np.sqrt(Z[1:])
RADII = (START, panel.R, B, C, 7 / 8, 15 / 16)
BITS = 24
SEED = 202612171421


def moments(radius):
    """Continuum disclosure of 1 and r², also on Arb balls."""
    r = radius
    exact = isinstance(r, arb)
    n = (1 - r * r).sqrt() if exact else sqrt(1 - r * r)
    j = r.asin() if exact else asin(r)
    for p in (2, 4):
        j = ((p - 1) * j - r ** (p - 1) * n) / p
    scale = 16 / ((arb.pi() if exact else pi) * r)
    return scale * j / 3, scale * (5 * j - r**5 * n) / 30


def first(m, d, p=P, z=Z):
    """The first two nonzero shells share increments once both are in view."""
    a = p[1] * z[1]
    g3 = (m[1] - d) / (a + p[3] * z[3])
    g1 = d / a + g3
    return (m[0] - p[1] * g1 - p[3] * g3) / p[0], g1, 0, g3


def residual(p, z, g):
    e = [q * (1 - t) for q, t in zip(p, g, strict=True)]
    u = sum(e)
    mu = sum(q * x for q, x in zip(e, z, strict=True)) / u
    v = sum(q * (x - mu) ** 2 for q, x in zip(e, z, strict=True)) / u
    return u, mu, v


def certify():
    """Outward arithmetic at the last shell, for the monotonicity proof."""
    with ctx.workprec(128):
        p = [arb(x.numerator) / x.denominator for x in EXACT]
        z = [arb(sum(x * x for x in rep)) / 256 for rep in panel.REPS]
        assert z[1] < arb(37) ** 2 / 2500 < z[3] < z[2]
        assert 2 * z[2] / 3 < z[1]
        g = first(moments(z[2].sqrt()), moments(z[3].sqrt())[1], p, z)
        assert all(0 < g[k] < 1 for k in [0, 1, 3]) and g[2] == 0
        _, mu, v = residual(p, z, g)
        assert 0 < mu < z[2] and v > 0
        low, high = mu - v / (z[2] - mu), mu + v / mu
        assert low < arb(154) / 1000 < 3 * z[2] / 5
        assert high > arb(636) / 1000 > arb(5) / 8
        return list(map(float, (mu, v, low, high)))


M_C = np.array(moments(C))
G_C = np.array(first(M_C, moments(B)[1]))
U, MU, V = residual(P, Z, G_C)


def raw(radius):
    if not 0 <= radius <= 1:
        raise ValueError("aperture sine must lie in [0,1]")
    if radius == 0:
        return np.zeros(4)
    return np.maximum(0, 1 - sqrt(1 - radius**2) / np.sqrt(1 - Z)) / radius


def gates(radius):
    """Four acceptance probabilities in the order of panel.REPS."""
    if radius < START:
        return gates(START) * raw(radius) / np.where(Z < START**2, raw(START), 1)
    if radius > 1:
        raise ValueError("aperture sine must lie in [0,1]")
    if radius == 1:
        return np.ones(4)
    m = moments(radius)
    if radius <= C:
        return np.array(first(m, moments(min(radius, B))[1]))
    delta, delta2 = m - M_C
    return G_C + (1 - G_C) * (delta + (Z - MU) * (delta2 - MU * delta) / V) / U


def local(i, score):
    """Threshold from just one station's orbit and local raw cap score."""
    if not 0 <= score <= 1:
        raise ValueError("raw score must lie in [0,1]")
    if score == 0 or score == 1:
        return score
    n2 = 1 - Z[i]
    radius = (n2 * score + sqrt(Z[i] + n2 * score**2)) / (1 + n2 * score**2)
    return gates(min(1, radius))[i]


def area(radius):
    return 8 / (45 * pi) * sqrt(1 - radius**2) * radius**4


def compare(f, mixed, frame, table, rng):
    """Partition a saved bank by first disclosure, sharing each ticket across cuts."""
    n = frame["trials_per_cell"]
    assert Fraction(frame["gain"]) == f.gain and frame["normal"] == list(
        map(str, f.normal)
    )
    bank = np.array(frame["second_bank"])
    assert (bank.sum(axis=1) == n).all()
    freq = np.diff(table, axis=0, prepend=0, append=1)
    assert freq.min() >= 0
    bins = np.array(
        [
            [rng.multinomial(count, freq[:, i]) for count in row]
            for i, row in zip(ORBIT, bank, strict=True)
        ]
    )
    assert (bins.sum(axis=2) == bank).all()
    d = float(f.gain)
    accumulated = np.cumsum(bins, axis=2)
    values = np.array(
        [
            WEIGHTS @ experiment.slope(accumulated[:, :, k], n, d)
            for k in range(len(RADII))
        ]
    )
    # Bernstein on all attempts. P(unequal activity) <= P(double admission).
    passed, signs = panel.observe(f, mixed)
    ray = signs / d
    factor = float(ray @ ray)
    y = (NODES @ ray) ** 2
    probability = table[:, ORBIT]
    predicted = probability @ (WEIGHTS * (WEIGHTS @ y - y))
    scale = np.array([area(r) for r in RADII])
    variance = passed**2 * (probability @ WEIGHTS**2)
    width = (
        18 / d**2 * (np.sqrt(2 * 26 * variance / n) + 4 * 26 * max(WEIGHTS) / (3 * n))
    )
    error = np.abs(predicted - factor * scale)
    assert np.max(error) < factor * 2 ** (-BITS - 1) + 1e-13
    assert (np.abs(values - predicted) < width).all()
    return np.stack(
        [values / scale, (width + error) / scale, np.full(len(scale), factor)]
    ), bins


def run():
    certificate = certify()
    source = (HERE / "receipt.json").read_bytes()
    receipt = json.loads(source)
    reg = panel.sky.registration()
    assert all(reg[k] == receipt[k] for k in ["manifest", "extract"])
    assert receipt["pilot_words"] == panel.native()
    assert receipt["orbit_masses"] == list(map(str, EXACT))
    table = np.array([gates(r) for r in RADII])
    ratio = np.array([P @ (raw(r) * (1 / 6 - Z / 3)) / area(r) for r in RADII])
    rounded = np.rint(table * 2**BITS) / 2**BITS
    result = {
        "seed": SEED,
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "receipt_sha256": hashlib.sha256(source).hexdigest(),
        "orbit_masses": list(map(str, EXACT)),
        "radii_squared": Z.tolist(),
        "residual_mu_variance_slope_bounds": certificate,
        "radii": list(RADII),
        "gates": table.tolist(),
        "ticket_bits": BITS,
        "raw_at_three_quarters": raw(panel.R).tolist(),
        "raw_over_desired": ratio.tolist(),
    }
    rng = np.random.default_rng(SEED)
    settings = panel.settings()
    digest = hashlib.sha256()
    for kind in ("ray", "mixture"):
        counts = []
        for f, frame in zip(settings, receipt[kind]["frames"], strict=True):
            data, bins = compare(f, kind == "mixture", frame, rounded, rng)
            digest.update(bins.astype("<i8").tobytes())
            counts.append(data)
        out = np.array(counts)
        assert np.all(abs(out[:, 0] - out[:, 2]) <= out[:, 1])
        result[kind] = {
            "held_observation_width_prediction": out[-1].T.tolist(),
            "all_normals_at_three_quarters": out[:, :, 1].tolist(),
            "largest_fraction_of_bound": np.max(abs(out[:, 0] - out[:, 2]) / out[:, 1]),
            "comparisons": len(counts) * len(RADII),
        }
    result["ticket_partition_sha256"] = digest.hexdigest()
    return experiment.rounded(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    saved = HERE / "aperture.json"
    if args.write:
        saved.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(saved.read_text()))
    print("Raw over continuum", data["raw_over_desired"])
    print("Held ray", data["ray"]["held_observation_width_prediction"])
