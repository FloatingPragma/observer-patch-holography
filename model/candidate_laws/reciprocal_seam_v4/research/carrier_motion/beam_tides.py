"""Recover three successive face weights and compare reversed pilots.

Input is signed electric data and the three oriented sums around faces.
The inversion uses neither a charge history nor a source coefficient.
"""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path

from .contrast_bounds import ONE, ZERO, ball

HERE = Path(__file__).parent
RAW = HERE / "beam_tides_returns.json"
PIN = "0b41b7e5085616029cfe3fbe088b3e3959b5a3af3e6f59cbe4aa75414bc82bc7"
TAPS = ("PV", "WZ", "TX", "PK", "VH", "HN", "GI")
P, W, T, K, V, N, G = range(7)
EPS = F(1, 10**10)
STRENGTH = 9
COVER = (1,) * 7 + (6, 10, 40)


def fixed(x):
    return ball(F(x), F(0))


def div(a, b):
    if b.hi < 0:
        return (ZERO - a) / (ZERO - b)
    if b.lo <= 0:
        raise ValueError("Unresolved pilot or singular faces")
    return a / b


def overlaps(x, y):
    return x.lo <= y.hi and y.lo <= x.hi


def bounds(x):
    scale = 10**14
    return [floor(x.lo * scale) / scale, ceil(x.hi * scale) / scale]


def read(rec):
    def half(row):
        lo, hi = row
        return [
            [
                ball((F(str(a)) - F(str(b))) / 2, c * EPS)
                for a, b in zip(x, y, strict=True)
            ]
            for x, y, c in zip(hi, lo, COVER, strict=True)
        ]

    return [half(rec[k]) for k in TAPS]


def solve(data, j):
    """Only WZ and TX, unaffected by the active current, enter here."""

    def row(src):
        x = data[src]
        u = [ZERO - sum(line[:j], ZERO) for line in x[7:]]
        v, w = (x[k][j] - x[k][j - 1] for k in (V, N))
        return *u, v, w

    a, b, c, v, w = row(W)
    d, e, f, x, y = row(T)
    det = b * d - a * e
    r1 = div(b * x - e * v, det)
    r4 = div(a * x - d * v, det)
    r6 = div(w + b * r4, c)
    assert overlaps(y, f * r6 - e * r4)
    return [r1, r4, r6]


def survey(d):
    first = [
        (ZERO - d[P][K][0]) / fixed(STRENGTH),
        d[V][N][0] / fixed(STRENGTH),
        (ZERO - d[G][N][0]) / fixed(STRENGTH),
    ]
    # At the active write a second inversion needs no face sum.
    r0 = ZERO - d[W][K][0]
    r2 = ZERO - d[T][P][0]
    r5 = d[T][T][0] - r2
    small = [
        div(ZERO - d[W][V][1], r0),
        div(d[T][N][1], r5 + r5 - r2),
        div(ZERO - d[W][N][1], r0 + r0),
    ]
    active = solve(d, 1)
    assert all(overlaps(x, y) for x, y in zip(small, active, strict=True))

    def faces(weights):
        return [ONE / r for r in weights]

    estimates = [faces(w) for w in (first, small, solve(d, 2))]
    return {
        "areas_per_step_squared": [list(map(bounds, u)) for u in estimates],
        "sums_at_h_one_third": [bounds(sum(row, ZERO) / fixed(9)) for row in estimates],
    }


def pair(d, receiver, j):
    return d[P][receiver][j] - d[receiver][P][j]


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    doc = json.loads(RAW.read_bytes())
    assert tuple(doc["taps"]) == TAPS and doc["strength"] == STRENGTH
    z = {}
    for stage, arms in doc["trials"].items():
        m = G if stage == "HG" else V
        inputs = {k: read(v) for k, v in arms.items()}
        control = inputs["held"]
        paths = {}
        for key, d in inputs.items():
            r = survey(d)
            r["early_W"] = bounds(pair(d, W, 1))
            r["third"] = {}
            for y, k in [(W, "W"), (T, "T")]:
                obs = pair(d, y, 2)
                if key in ("geometry", "held"):
                    assert overlaps(obs, ZERO)
                r["third"][k] = bounds(obs)
            paths[key] = r
        # Use only the P return difference on each pair, predicting
        # both reversals with the held impulse at the active port.
        slopes = [div(control[m][y][1], control[m][P][0]) for y in (W, T)]
        contrasts = {}
        for a, b in [
            ("selected", "remaining"),
            ("hidden+", "hidden-"),
            ("read+", "read-"),
            ("bias+", "bias-"),
        ]:
            d, e = inputs[a], inputs[b]
            local = d[P][P][1] - e[P][P][1]
            trial = {"P_second": bounds(local)}
            for y, k, gain in zip((W, T), ("W", "T"), slopes, strict=True):
                observed = pair(d, y, 2) - pair(e, y, 2)
                pred = local * gain
                assert overlaps(observed, pred)
                assert overlaps(observed, ZERO) == (
                    a == "read+" or (a != "selected" and stage == "HG")
                )
                trial[k] = {"prediction": bounds(pred), "observed": bounds(observed)}
            contrasts[a] = trial
        z[stage] = {
            "held_factors": list(map(bounds, slopes)),
            "contrasts": contrasts,
            "records": paths,
        }
    return {
        "manifest_sha256": doc["manifest_sha256"],
        "pilot_sha256": PIN,
        "assumed_error_per_link_mean": float(EPS),
        "scope": "Signed reversal on one moving contact and the two held neighbours. No identification of a bulk area.",
        "stages": z,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
