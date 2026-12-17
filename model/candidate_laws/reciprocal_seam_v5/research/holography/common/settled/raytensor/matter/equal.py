"""Common attenuation before both local and reference scores on the v5 fork."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt

import numpy as np

from .. import experiment, panel
from .check import HERE, ROOT, SHA

D = F(7, 128)
N = 2**46
SEED = 202612171547
X = 31
OLD = "3cae047a86aec43f59b5aa08b6569e6b0d7dee2cfd989fed06877f9d3bf3121a"
CASES = ("sharp", "independent", "shared_coin")
# Number of native passes and retained copies, before looking at signs.
CELLS = ((0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2))


def statuses(p, k, shared):
    one = 2 * p * (1 - p)
    both = p * p
    coincident = k if shared else k * k
    weights = [
        (1 - p) ** 2,
        one * (1 - k),
        one * k,
        both * (1 - 2 * k + coincident),
        2 * both * (k - coincident),
        both * coincident,
    ]
    assert sum(weights) == 1 and min(weights) >= 0
    assert sum(n * a for (_, n), a in zip(CELLS, weights, strict=True)) == 2 * p * k
    return weights


def paired(local, ref, mean):
    """Only a fully kept pair has nonzero score. Local address has zero mean."""
    Y = [F(local, 2), F(1 - local), F(local, 2)]
    Z = [(ref - ref * mean) / 2, F(1 - ref), (ref + ref * mean) / 2]
    plus = minus = F(0)
    for i, a in enumerate(Y):
        for j, b in enumerate(Z):
            plus += a * b * max(j - i, 0) / 2
            minus += a * b * max(i - j, 0) / 2
    tied = (1 - plus - minus) / 2
    law = [plus / 2, minus / 2, tied / 2] * 2 + [tied]
    assert min(law) >= 0 and sum(law) == 1
    return law


def width(var, limit, n=N):
    return sqrt(2 * X * var / n) + 2 * limit * X / (3 * n) + 1e-13


def survey(rng, f, case, pilots, weights):
    passed, values = panel.observe(f, case == "independent")
    p = F(float(passed))
    h = sum(
        w
        * (sum(F(float(t)) * F(float(b)) for t, b in zip(v, values, strict=True)) / 3)
        ** 2
        for v, w in zip(pilots, weights, strict=True)
    )
    assert h == sum(F(float(b)) ** 2 for b in values) / 54
    k = D / f.gain
    bad = case == "shared_coin"
    mass = statuses(p, k, bad)
    # The probability a pair survives both tests multiplies the conditional score.
    mean = h / p**2
    laws = {(i, j): np.array(paired(i, j, mean), float) for i in (0, 1) for j in (0, 1)}
    full = np.array(
        [
            [float(a * b) * laws[int(i == 5), int(j == 5)] for j, b in enumerate(mass)]
            for i, a in enumerate(mass)
        ]
    )
    np.testing.assert_allclose(full.sum(), 1, atol=1e-14, rtol=0)
    # Last bin is a nonzero residual. Keep native and attenuator failures in the sample.
    counts = rng.multinomial(N, full.ravel()).reshape(6, 6, 7)
    other = rng.multinomial(N, np.array(mass, float))
    marks = counts.sum((0, 1))
    raw = int(marks[0] + marks[3] - marks[1] - marks[4]) / N
    gain = float(D) ** 2
    t, *v = map(float, f.normal)
    upper = min(1, float(f.gain) * (t + np.linalg.norm(v)))
    var = upper**2 * float(k if bad else k * k)
    return {
        "normal": list(map(str, f.normal)),
        "native_gain": str(f.gain),
        "keep": str(k),
        "joint": counts.tolist(),
        "unsigned_status": other.tolist(),
        "one": [
            sum(other[i] * n for i, (_, n) in enumerate(CELLS)) / (2 * N),
            width(1, 1),
        ],
        "raw": [raw, width(var, 2)],
        "signed": [108 * raw / gain, 108 * width(var, 2) / gain],
        "unsigned": [other[5] / (N * gain), width(var, 1) / gain],
    }


def recover(rows):
    tab, last = panel.decoder()
    a = last @ tab
    raw, error = np.array([r["raw"] for r in rows]).T
    b, e = np.array([r["signed"] for r in rows]).T
    return {
        "forecast_raw": [a @ raw[:10], abs(a) @ error[:10]],
        "withheld_raw": [raw[10], error[10]],
        "components": (tab @ b[:10]).tolist(),
        "widths": (abs(tab) @ e[:10]).tolist(),
        "forecast": [a @ b[:10], abs(a) @ e[:10]],
        "withheld": [b[10], e[10]],
        "frames": rows,
    }


def run():
    assert (
        sha256(
            (
                HERE / "../../../../../../cloud/receipts/level202-r13952/manifest.json"
            ).read_bytes()
        ).hexdigest()
        == SHA
    )
    source = (ROOT / "receipt.json").read_bytes()
    assert sha256(source).hexdigest() == OLD
    data = json.loads(source)
    assert panel.sky.registration()["manifest"] == data["manifest"] == SHA
    assert panel.native() == data["pilot_words"]
    v, _, m = panel.design()
    assert not v[0].any()
    weights = [a / n for a, n in zip(m, (1, 24, 24, 8), strict=True) for _ in range(n)]
    frames = panel.settings()
    assert len(frames) == 11 and min(f.gain for f in frames) == D
    rng = np.random.default_rng(SEED)
    banks = {
        case: recover([survey(rng, f, case, v, weights) for f in frames])
        for case in CASES
    }
    old = []
    for row, f in zip(data["ray"]["frames"], frames, strict=True):
        assert row["normal"] == list(map(str, f.normal)) and F(row["gain"]) == f.gain
        n = row["trials_per_cell"]
        t, *w = map(float, f.normal)
        d = float(f.gain)
        old.append(
            [
                row["unsigned_pairs"] / n / d**2,
                width(min(1, d * (t + np.linalg.norm(w))) ** 2, 1, n) / d**2,
            ]
        )
    return {
        "manifest": SHA,
        "previous": OLD,
        "seed": SEED,
        "n": N,
        "gain": str(D),
        "drive_magnitude": "1/36",
        "status_native_kept": [list(t) for t in CELLS],
        "marks": ["D+", "D-", "D both", "B+", "B-", "B both", "neither"],
        "banks": banks,
        "old_sharp_unsigned": old,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "equal.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1) + "\n")
    else:
        experiment.replay(result, json.loads(path.read_text()))
    for name, bank in result["banks"].items():
        print(name, bank["forecast"], bank["withheld"], bank["frames"][10]["unsigned"])
