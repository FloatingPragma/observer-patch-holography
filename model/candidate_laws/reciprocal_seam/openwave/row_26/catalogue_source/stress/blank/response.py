"""Exact score, uniform Gaussian entropy bounds and controls on one catalogue contact."""

from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "opening"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
EPS = F(1, 1024)
DIRECTIONS = {"cross": (-1, 0, 1), "reverse": (1, 0, -1), "null": (2, -3, 1)}


def moment(mu, weights, n):
    return sum(q * m**n for q, m in zip(weights, mu, strict=True))


def gram_bound(mu, weights, lower=6):
    # Squared L² distance relative to the vacuum. Centre by removing power 0.
    order = 10
    r = max(map(abs, mu)) ** 2 / lower
    assert 0 < r < 1
    partial = sum(
        moment(mu, weights, j) ** 2 / (lower**j * factorial(j)) for j in range(1, order)
    )
    tail = sum(map(abs, weights)) ** 2 * r**order / factorial(order)
    return partial + tail / (1 - r / (order + 1))


def ceil_sqrt(y):
    n = 10**9
    z = F(isqrt(y.numerator * n**2 // y.denominator) + 1, n)
    assert z**2 >= y
    return z


def inputs():
    source = (SOURCE / "readings.json").read_bytes()
    phases = (SOURCE / "phases.json").read_bytes()
    a, b = map(json.loads, [source, phases])
    assert a["manifest_sha256"] == b["manifest_sha256"] == PIN
    assert b["price_sha256"] == sha256(source).hexdigest()
    first = b["cases"][1]
    case = a["cases"][1]
    assert first["faces"] == case["faces"] == [77348, 77458]
    assert first["K"] == "2"
    assert case["resistance"] == ["145/204"] * 2
    # 4 sqrt(3) <= variance <= 18 sqrt(3) * 59/204.
    assert 6**2 < 16 * 3 and 3 * (18 * F(59, 204)) ** 2 < 10**2
    means = []
    rates = []
    for i, j in zip(case["trials"], first["trials"], strict=True):
        assert i["colours"] == j["colours"]
        v, other = map(F, i["seam"])
        assert v == other
        means.extend((v, v + 3))
        rates.append(-3 * F(j["by_gain_endpoint"][0][0]) / 2)
    return means, rates, sha256(phases).hexdigest()


def response(mu, rates, x):
    assert sum(x) == 0
    u = [sgn * F(d, 2) for d in x for sgn in (-1, 1)]
    p = [F(1, 4), F(1, 12)] * 3
    assert sum(p) == 1 and sum(u) == moment(mu, u, 1) == 0
    slope = moment(mu, u, 2) / 36
    assert slope == sum(d * price for d, price in zip(x, rates, strict=True))
    error = ceil_sqrt(gram_bound(mu, p) * gram_bound(mu, u)) * EPS / (1 - EPS)
    assert error < F(1, 10000)
    limits = sorted(18 * slope / s for s in (6, 10))
    assert not slope or abs(limits[0]) > error and abs(limits[1]) > error
    return dict(
        x=x,
        work=str(slope),
        variance_times_score_slope=str(18 * slope),
        third_moment_slope=str(moment(mu, u, 3)),
        error=str(error),
        entropy_bounds=[str(limits[0] - error), str(limits[1] + error)],
    )


def run():
    mu, prices, pin = inputs()
    assert mu[2] == -mu[3] == -F(3, 2)
    rows = {k: response(mu, prices, x) for k, x in DIRECTIONS.items()}
    assert F(rows["cross"]["work"]) == F(35, 816)
    assert F(rows["reverse"]["work"]) == -F(35, 816)
    assert rows["null"]["work"] == "0" and F(rows["null"]["third_moment_slope"])
    return dict(
        manifest_sha256=PIN,
        phases_sha256=pin,
        shifts=list(map(str, mu)),
        active_fraction=str(EPS),
        variance_range=[6, 10],
        slopes_per_active_fraction=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep checks enabled")
    print(json.dumps(run(), indent=2))
