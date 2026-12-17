"""A reset on disagreement or equal transverse counts after a polar reading."""

import json
from math import atanh, cosh, sqrt, tanh
from pathlib import Path

import numpy as np

from ..sky import sky as s

HERE = Path(__file__).resolve().parent
SEED = 20261217120133
M = 1 << 20


def ticks(z, t):
    """Columns are the successive accepted trials, grouped in pairs."""
    diff = z[:, 0] != z[:, 1]
    gap = np.r_[0, np.cumsum(t[:, 0].astype(int) - t[:, 1])]
    last = np.maximum.accumulate(np.where(diff, np.arange(1, len(z) + 1), 0))
    hits = gap[1:] == gap[last]
    return int(hits.sum()), int(diff.sum()), int((diff | (t[:, 0] == t[:, 1])).sum())


def finite(d, bound):
    if d == 0:
        return 1 / bound
    return sqrt(d) / tanh(bound * atanh(sqrt(d)))


def experiment(rng, q, r, axis="Z", size=M):
    i = s.AXES.index(axis)
    vec = r * np.eye(3)[i]
    # On fresh copies, retain AC, leaving the other branch and D report intact.
    probs = s.response(q, vec, s.effects(False, axis))
    v = probs[0] / (probs[0] + probs[1])
    misses = int(rng.negative_binomial(2 * size, probs[0] + probs[1]))
    z = rng.random((size, 2)) < v
    # Sharp endpoint, then one AC pulse, then position on the same copy.
    # For X the recorded hit may be at H,J. First route it to the matching
    # vacant AC slot by a whole swap on each link.
    transfer = abs(s.product((2,))[2, [3, 2]]) ** 2
    assert np.max(abs(transfer - 0.5)) < 1e-13
    t = rng.random(z.shape) < transfer[z.astype(int)]
    k, g, immediate = ticks(z, t)
    d = 2 * v * (1 - v)
    a = sqrt(d)
    if a > 0:
        excess = (1 - a) ** 2 / (2 * a)
        sd = sqrt((size * a + excess) * (1 - a) / a)
        assert abs(k - size * a) < 6 * sd + excess
    else:
        sd = None
    return {
        "pairs": size,
        "missed": misses,
        "polar_plus": int(z.sum()),
        "transverse_plus": int(t.sum()),
        "ticks": k,
        "disagreements": g,
        "memoryless": immediate,
        "per_primary": k / (2 * size + misses),
        "pair_rate": k / size,
        "predicted_pair_rate": a,
        "sd_upper": sd,
        "relative": sqrt(2) * k / size,
        "bounded": {n: finite(d, n) for n in (4, 8, 16)},
    }


def native(r):
    out = []
    weights = np.array([(1 + r) / 2, (1 - r) / 2])
    for n in range(9):
        row = s.product((2,) * n)[2, 2:4]
        out.append(round(float(abs(row) ** 2 @ weights), 12))
    assert out[:5] == out[4:]
    return out


def run():
    raw = s.registration()
    s.pulse_checks()
    prev = json.loads((Path(s.__file__).parent / "sky.json").read_text())
    assert prev["source"]["manifest"] == raw["manifest"]
    rng = np.random.default_rng(SEED)
    trials = {}
    for key, z in prev["readings"].items():
        q = float(key)
        held = 1 / cosh(atanh(z["r_from_Z"]))
        trials[key] = {
            "from_sky": held,
            "from_fisher": sqrt(
                z["horizon_coefficient"] / z["directions"][2]["information"]
            ),
            "reference": experiment(rng, q, 0.0),
            "observed": experiment(rng, q, 0.6),
        }
        trial = trials[key]
        trial["per_primary_ratio"] = (
            trial["observed"]["per_primary"] / trial["reference"]["per_primary"]
        )
        trial["per_pair_ratio"] = (
            trial["observed"]["ticks"] / trial["reference"]["ticks"]
        )
        assert abs(trial["per_primary_ratio"] - trial["from_fisher"]) < 0.003
    extra = {str(r): experiment(rng, 0.5, r) for r in (0.25, 0.5, 0.8, 1.0)}
    return {
        "manifest": raw["manifest"],
        "homes": raw["homes"],
        "seed": SEED,
        "trials": trials,
        "other_radii": extra,
        "other_axes": {i: experiment(rng, 0.5, 0.6, i) for i in "XY"},
        "native": {str(r): native(r) for r in (0.25, 0.6, 0.8, 1.0)},
    }


if __name__ == "__main__":
    (HERE / "results.json").write_text(json.dumps(run(), indent=2) + "\n")
