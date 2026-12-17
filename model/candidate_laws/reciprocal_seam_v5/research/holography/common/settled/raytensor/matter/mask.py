"""One H journal for the central action aperture. All hidden settings are integrated out."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from math import ceil, isqrt, sqrt

import numpy as np

from .. import pairs, panel, uniform
from .check import HERE, ROOT, SHA

SEED = 202612171527
BLOCK = 2**49
C = F(4895419449262839, 10**22)
R = F(1, 8)
TAIL = 30
BIAS = 3e-8


def ticket(y):
    # Round sqrt((1-R^2)/(1-|y|^2)) down at 64 fractional bits.
    t = (1 - R * R) / (1 - y @ y)
    return max(F(0), (1 - F(isqrt((t.numerator << 128) // t.denominator), 2**64)) / R)


def calibrate(raw, settings):
    rows = np.array(json.loads(raw, parse_float=F), dtype=object)
    sites = rows[:, :3]
    a = rows[:, 3] / rows[:, 3].sum()
    assert min(a) > 0
    V, _, m = panel.design()
    v = np.array([[F(float(x)) for x in row] for row in V], dtype=object)
    w = np.array(
        [z / n for z, n in zip(m, [1, 24, 24, 8], strict=True) for _ in range(n)],
        dtype=object,
    )
    uniform.hardware()
    uniform.certify()
    g = np.full(len(w), F(0), dtype=object)
    marginal = g.copy()
    for y, weight in zip(sites, a, strict=True):
        assert y @ y <= uniform.MAX**2
        assert all((y @ f.normal[1:]) ** 2 < 1 - y @ y for f in settings)
        k = F(2, 7) * (3 * (1 + v @ y) ** 2 + (1 - y @ y) * (1 - (v * v).sum(axis=1)))
        assert k @ w == 1 and min(k) > 0
        np.testing.assert_allclose(
            uniform.gate(np.array(y, float), V),
            np.array(k * uniform.P, float),
            rtol=0,
            atol=3e-12,
        )
        marginal += weight * k
        g += weight * ticket(y) * k
    assert max(abs(marginal - 1)) < F(1, 10**12)
    # Calibration check only. Never insert a target contrast into the generator.
    for i, j in pairs.IJ:
        coeff = (w * g) @ (F(int(i == j), 6) - v[:, i] * v[:, j])
        assert abs(coeff - C * int(i == j)) < F(1, 10**17)
    return g, g @ w


def rates(f, mixed, shuffle, g, b):
    # Conditional on admission. The private reference and score switch live
    # in pairs.latent. Shuffle breaks only the association of admission with the label.
    _, tab = pairs.latent(f, mixed)
    pos, neg, stay = b * tab.sum(axis=0) if shuffle else g @ tab
    assert pos + neg + 2 * stay == b and min(pos, neg, stay) >= 0
    # Sequential binomials at the rounded probabilities used by the sampler.
    dec = tuple(map(float, (b, pos / b, neg / (b - pos))))
    s, h, k = map(F, dec)
    assert abs(s * h - pos) + abs(s * (1 - h) * k - neg) < F(1, 10**18)
    return dec


def sample(rng, f, prob):
    # Draw independent blocks. Sum in Python because the rejected counts
    # for the lowest gain can exceed int64. Never coerce the budget to float.
    total = ceil(F(2**54, 1) / (uniform.P * f.gain**2))
    blocks, last = divmod(total, BLOCK)
    sizes = np.full(blocks + 1, BLOCK, dtype=np.int64)
    sizes[-1] = last
    accept = rng.binomial(sizes, float(uniform.P))
    shown = rng.binomial(accept, prob[0])
    pos = rng.binomial(shown, prob[1])
    neg = rng.binomial(shown - pos, prob[2])
    same = rng.binomial(shown - pos - neg, 0.5)
    active = np.stack([pos, neg, same], axis=1)
    d = rng.binomial(active, 0.5)
    latent = np.c_[d, active - d, shown - active.sum(axis=1)]
    n = sum(map(int, accept))
    # Only the two marginal D/B/blank histograms reach H.
    return {
        "proposals": total,
        "misses": total - n,
        "wait": n - int(shown.sum()),
        "labels": pairs.public(latent).sum(axis=1).tolist(),
    }


def observe(game, f, b):
    n = game["proposals"] - game["misses"]
    labels = game["labels"]
    assert n > 0 and game["wait"] >= 0 and game["misses"] >= 0
    assert all(
        len(row) == 3 and min(row) >= 0 and sum(row) + game["wait"] == n
        for row in labels
    )
    delta = labels[1][2] - labels[0][2]
    val = 18 * delta / (n * f.gain**2 * C)
    d = float(f.gain)
    gamma = float(f.normal[0])
    var = min(1, d * (gamma + sqrt(gamma**2 - 1))) ** 2 * float(b) + 1e-18
    scale = 18 / (d * d * float(C))
    return float(val), scale * scale * var / n, 2 * scale / n


def invert(games, settings, b):
    z, var, lim = np.array(
        [observe(r, f, b) for r, f in zip(games, settings, strict=True)]
    ).T
    decoder, held = panel.decoder()

    def contrast(c):
        dist = (
            sqrt(2 * TAIL * ((c * c) @ var))
            + 2 * TAIL / 3 * max(abs(c) * lim)
            + BIAS * sum(abs(c))
        )
        return [round(float(c @ z), 10), (ceil(1e9 * dist) + 1) / 1e9]

    pred = np.r_[held @ decoder, 0]
    return {
        "normal": [contrast(c) for c in np.eye(11)],
        "tensor": [contrast(np.r_[c, 0]) for c in decoder],
        "forecast": contrast(pred),
        "forecast_minus_held": contrast(pred - np.eye(11)[-1]),
    }


def unsigned(row, f):
    assert row["normal"] == list(map(str, f.normal)) and F(row["gain"]) == f.gain
    n = row["trials_per_cell"]
    gamma = float(f.normal[0])
    d = float(f.gain)
    lim = min(1, d * (gamma + sqrt(gamma * gamma - 1)))
    width = (lim * sqrt(2 * TAIL / n) + 2 * TAIL / (3 * n)) / d**2
    return [
        round(float(row["unsigned_pairs"] / (n * f.gain**2)), 10),
        (ceil(1e9 * width) + 1) / 1e9,
    ]


def run():
    source = (ROOT / "receipt.json").read_bytes()
    src = json.loads(source)
    path = ROOT / "../../../../../cloud/receipts/level202-r13952/manifest.json"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == src["manifest"] == SHA
    assert panel.native() == src["pilot_words"]
    raw = (ROOT / "screen_sites.json").read_bytes()
    frames = panel.settings()
    g, b = calibrate(raw, frames)
    result = {
        "manifest": SHA,
        "sites_sha256": hashlib.sha256(raw).hexdigest(),
        "source_sha256": hashlib.sha256(source).hexdigest(),
        "seed": SEED,
        "admit": str(uniform.P),
        "disclose": float(b),
        "tail": TAIL,
        "normal_gain": [list(map(str, [*f.normal, f.gain])) for f in frames],
    }
    rng = np.random.default_rng(SEED)
    for kind in ("ray", "mixture", "shuffle"):
        games = [
            sample(rng, f, rates(f, kind == "mixture", kind == "shuffle", g, b))
            for f in frames
        ]
        row = invert(games, frames, b)
        if kind != "shuffle":
            row["independent_unsigned"] = unsigned(src[kind]["frames"][-1], frames[-1])
        row["journal"] = games
        result[kind] = row
    return result


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--write", action="store_true")
    args = opt.parse_args()
    result = run()
    dst = HERE / "mask.json"
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        dst.write_text(text)
    else:
        assert dst.read_text() == text
    for kind in ("ray", "mixture", "shuffle"):
        row = result[kind]
        print(kind, row["forecast"], row["normal"][-1], row.get("independent_unsigned"))
