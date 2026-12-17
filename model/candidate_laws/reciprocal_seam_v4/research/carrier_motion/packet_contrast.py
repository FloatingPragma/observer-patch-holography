"""How much of the Maxwell reading can be lost on retaining just the means?

Quantifier order: every calibration-compatible map admits a pair of preparations.
The exact correction depends on that map. No pair of new observations is claimed.
"""

import json
from fractions import Fraction as F

from .outer_check import read
from .outer_echo import NAMES
from .registration import HERE, digest

# Project the forward VX' imaginary calibration row onto the joint
# null space of normalization, starting centre and displacement. Scale
# to unit peak, round, and restore sum zero. Verify without an SVD.
VECTOR = [
    -67680327,
    19791536,
    -71860388,
    47871548,
    -80250821,
    100000000,
    95845053,
    -47913905,
    4197304,
]


def apply(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def make():
    sources = [
        "packet_map",
        "packet_grid",
        "packet_compare",
        "packet_weyl_signs",
        "packet_weyl",
    ]
    m, g, c, s, w = map(read, sources)
    fp = {k: digest(HERE / (k + ".json")) for k in sources}
    assert all(o["manifest_sha256"] == m["manifest_sha256"] for o in [g, c, s, w])
    assert g["map"] == c["inputs"]["packet_map"] == fp["packet_map"]
    assert c["inputs"]["packet_grid"] == fp["packet_grid"]
    assert (
        w["signs"] == fp["packet_weyl_signs"]
        and w["base"] == s["base"] == m["inputs"]["packet_returns"]
    )
    assert s["labels"] == NAMES and s["trials"] == 2**58
    assert s["words"][8] == [[1, 0.38], [8, 0.10]]
    n = [F(v, 10**8) for v in VECTOR]
    assert sum(n) == 0 and max(map(abs, n)) == 1
    norm = sum(map(abs, n))
    p = m["homes"]["P"]
    x = [[F(z) for z in row] for row in p["positions"]]
    t = [[F(z) for z in row] for row in p["certificate"]["terminal"]]
    z = [
        pt + [apply(row, col) - pt[j] for j, col in enumerate(zip(*x, strict=True))]
        for pt, row in zip(x, t, strict=True)
    ]
    miss = max(abs(apply(n, col)) for col in zip(*z, strict=True))
    R = [[F(v, g["scale"]) for v in row] for row in g["allocation"]]
    cost = max(sum(map(abs, row)) for row in R)
    assert c["cube"]["response_error"] < 0.032 and miss < F(4, 10**9)
    # Z denotes the true 6 by 9 map. Solve ZR u = Zn, k = n - R u.
    rad = (miss + norm * F(289, 10**6)) / (1 - F(32, 1000))
    margin = F(1, 9) - (1 + cost * rad) / 10
    assert margin > F(8, 1000)
    homes = {}
    for i, h in enumerate("PW"):
        a = [F(2 * s["calibration"][k][0][i][8][1], s["trials"]) - 1 for k in NAMES]
        loss = sum(abs(apply(a, col)) for col in zip(*R, strict=True)) * rad
        # Difference of two positive unit mixtures costs two row errors.
        separation = (apply(a, n) - loss) / 5 - 2 * F(1, 10**7)
        assert separation > F(124, 10000)
        homes[h] = {
            "uncorrected": float(apply(a, n) / 5),
            "minimum_change": float(separation),
        }
    return {
        "manifest_sha256": m["manifest_sha256"],
        "inputs": fp,
        "labels": NAMES,
        "vector": VECTOR,
        "residual": float(miss),
        "correction": float(rad),
        "min_weight": float(margin),
        "homes": homes,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
