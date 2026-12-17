"""Two first-angular components at the same positive frequency.

The reader takes signed electric histories on six spokes and six rim links.
All projections and subsequent finite forecasts use exact rational arithmetic.
"""

import itertools
import json
from fractions import Fraction as F
from math import sqrt

import numpy as np
import sympy as sp

from . import sky_bearing as b
from .registration import HERE, digest

TAPES = HERE / "sky_modes_tapes.json"
COS = F(13, 18)
SIN2 = 1 - COS**2


def apply(values, shifts):
    """Each shift is K minus one root, with K=18-9(S+S^-1)."""
    for l in shifts:
        values = (18 - l) * values[1:-1] - 9 * (values[:-2] + values[2:])
    return values


def band(values):
    # ((K-5)^2-7)(K-7)(K-8) / (-42) has unit response at K=5.
    part = apply(values, (7, 8))
    return (apply(part, (5, 5)) - 7 * part[2:-2]) / F(-42)


def decode(samples):
    E = np.array([list(map(F, row)) for row in samples], object)
    # Filtered spoke increments from n=5,...,11. Their over-time
    # second differences are independent of the static part.
    U = band(np.diff(E[:, :6], axis=0, prepend=np.zeros((1, 6), object)))
    # On the rim also kill K=0, retaining n=6,...,10.
    rim = apply(band(E[:, 6:]), (0,)) / F(5)
    return U, rim


def det(a, c):
    return a[0] * c[1] - a[1] * c[0]


def survey(U, rim):
    # Start only with two contacts of the first observer and two times.
    near = U[:2, 1:3]
    predicted = np.empty_like(U)
    predicted[:2, 1:3] = near
    predicted[:2, 0] = near[:, 0] - near[:, 1]
    for j in range(3, 6):
        predicted[:2, j] = predicted[:2, j - 1] - predicted[:2, j - 2]
    for t in range(2, len(U)):
        predicted[t] = 2 * COS * predicted[t - 1] - predicted[t - 2]
    wedge = det(*near)
    residual = abs(predicted - U)
    # No rim readings occur in the fit.
    flows = []
    for t in range(1, len(rim)):
        B = U[t + 1]
        flows.append(sum((rim[t] + rim[t - 1]) * (B + np.roll(B, -1))) / 4)
    return wedge, residual, flows


def powers(U):
    a, c = U[:2]
    wedge = det(a[:2], c[:2])
    total = sum(a * a + c * c - 2 * COS * a * c) / (6 * SIN2)
    delta = float(wedge) / sqrt(3 * float(SIN2) / 4)
    assert total**2 >= wedge**2 / (3 * SIN2 / 4)
    return [(float(total) + delta) / 2, (float(total) - delta) / 2]


def trial(rec):
    data = {k: decode(v) for k, v in rec.items()}
    table = {}
    for name, (U, rim) in data.items():
        W, res, flow = survey(U, rim)
        row = {
            "wedge": str(W),
            "max_miss": str(res.max()),
            "spare_miss": str(res[:, 3].max()),
            "net": list(map(str, flow)),
        }
        if name.startswith("ten"):
            assert res.max() > 0
        else:
            assert not res.any() and flow == [27 * W / 5] * 4
            row["positive_frequency_weights"] = powers(U)
            assert all(det(s[:2], t[:2]) == W for s, t in itertools.pairwise(U))
        table[name] = row

    assert table["first"]["wedge"] == "1/108"
    assert table["last"]["wedge"] == table["opposite"]["wedge"] == "-1/108"
    for name in (
        "empty",
        "source",
        "pilot",
        "source_late",
        "pilot_late",
        "together",
        "rest",
    ):
        assert table[name]["wedge"] == "0"
    for target, terms in {
        "first": ["source", "pilot_late"],
        "last": ["pilot", "source_late"],
        "together": ["source", "pilot"],
    }.items():
        for i in range(2):
            assert (data[target][i] == sum(data[term][i] for term in terms)).all()
    return table


def spectra(window):
    C = sp.Matrix([p[2] for p in window["pilots"]])
    x = sp.Symbol("x")

    def spec(K):
        p = K.charpoly(x).as_poly()
        return p, sp.gcd(p, p.diff())

    K = C.T * C
    _poly, gcd = spec(K)
    assert gcd.degree() == 0
    a = 6 * sp.eye(10) - K
    p = sp.factor(a.charpoly(x).as_expr())
    return str(p)


def covered(w, base):
    """Find a missed resonance with ten response moments of each spoke."""
    C = sp.Matrix([p[2] for p in base["pilots"]])
    A = 6 * sp.eye(10) - C.T * C
    source = 3 * w["signed_incidence"] * sp.eye(10)[:, w["faces"][1]]
    x = sp.Symbol("x")
    p = A.charpoly(x).as_poly()
    q = sp.div(p, sp.Poly(x, x))[0]
    prior, now = sp.Poly(0, x), sp.Poly(1, x)
    mat = []
    for _ in range(10):
        mat.append([now.nth(i) for i in range(10)])
        prior, now = now, now * sp.Poly((12 + x) / 9, x) - prior
    readings = sp.Matrix(
        [[sp.Rational(t) for t in row[:6]] for row in w["records"]["ten_source"]]
    )
    dy = -9 * (readings - sp.zeros(1, 6).col_join(readings[:-1, :]))
    moments = sp.Matrix(mat).inv() * dy[:10, :]

    def image(f):
        return sp.Matrix([[f.nth(i) for i in range(10)]]) * moments

    missing = image(q) / q.nth(0)
    assert missing[0, 1:4] == sp.zeros(1, 3) and abs(missing[0]) == sp.Rational(3, 4)
    # Determine multiplicity from the measured Krylov matrix; the characteristic
    # polynomial propagates the ten moments without seeing another reading.
    extended = moments.copy()
    for j in range(9):
        extended = extended.col_join(
            -sum((p.nth(i) * extended[j + i, :] for i in range(10)), sp.zeros(1, 6))
        )
    ranks = [
        sp.Matrix(10, 10, lambda i, j, k=k: extended[i + j, k]).rank() for k in range(6)
    ]
    assert ranks == [8, 9, 3, 9, 8, 7]
    together = sp.Matrix.hstack(
        *(sp.Matrix(10, 10, lambda i, j, k=k: extended[i + j, k]) for k in (1, 0))
    )
    assert together.rank() == 10
    for n in range(10, 15):
        assert image(now.rem(p)) == dy[n, :]
        prior, now = now, now * sp.Poly((12 + x) / 9, x) - prior
    # Check every column against spatial propagation and the original receipts.
    vectors = sp.Matrix.hstack(
        *(sp.eye(10)[:, i] - sp.eye(10)[:, w["faces"][0]] for i in w["faces"][1:])
    )
    for i in range(10):
        assert moments[i, :] == (A**i * source).T * vectors
    cases = json.loads(b.sky.TAPES.read_bytes())["cases"]
    records = next(
        t["original"]
        for t in cases
        if str(base["root"]) in t["original"] and t["original"][str(base["root"])]
    )
    for i in range(1, 4):
        left, right = map(str, w["spokes"][i])
        if left in records:
            ref = records[left][right]
            sign = 1
        else:
            ref = records[right][left]
            sign = -1
        assert all(sign * sp.Rational(t) == readings[j, i] for j, t in enumerate(ref))
    return {"ranks": ranks, "zero_adjacency_mode": [str(k) for k in missing]}


def make():
    t = json.loads(TAPES.read_bytes())
    assert digest(b.TAPES) == t["input_sha256"]
    assert digest(b.sky.cf.MANIFEST) == t["manifest_sha256"]
    full = json.loads(b.TAPES.read_bytes())
    assert t["strict"] == {"0": "1/2", "3": "1/2"}
    results = []
    for w, base in zip(t["windows"], full["windows"], strict=True):
        assert w["launch"] == base["launch"]
        chart = spectra(base)
        C = sp.Matrix([p[2] for p in base["pilots"]])[:, w["faces"]]
        x = sp.Symbol("x")
        expected = ((x - 5) ** 2 - 7) * (x - 5) ** 2 * (x - 7) ** 2 * (x - 8)
        assert sp.expand((C.T * C).charpoly(x).as_expr() - expected) == 0
        table = trial(w["records"])
        first = decode(w["records"]["first"])[0]
        rows = ("empty", "source", "pilot_late", "first")
        mean = sum(F(table[k]["net"][0]) for k in rows) / 4
        assert mean == F(1, 80)
        results.append(
            {
                "source": w["launch"],
                "second": w["pilot"],
                "near": w["spokes"][1:3],
                "spare": w["spokes"][3],
                "two_stops": [list(map(str, row[1:4])) for row in first[:2]],
                "all_trial_net": str(mean),
                "ten_adjacency": chart,
                "original": covered(w, base),
                "trials": table,
            }
        )

    return {
        "manifest_sha256": t["manifest_sha256"],
        "input_sha256": digest(TAPES),
        "windows": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, sort_keys=True))
