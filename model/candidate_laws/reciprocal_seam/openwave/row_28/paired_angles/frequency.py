"""A one-sided test of the stationary clock ratio on the very same ray."""

from fractions import Fraction as F
from itertools import permutations
import json
from math import isqrt

from . import measure as ray

HERE = ray.HERE
GRID = 10**18


def bounds(z):
    """Outward rational square-root bounds."""
    i = isqrt(z.numerator * GRID**2 // z.denominator)
    return F(i, GRID), F(i + 1, GRID)


def upper(alpha, phi, beta):
    """Enclose sin β (cos β−cos φ cos α) / (sin α (cos φ cos β−cos α))."""
    a, p, b = map(ray.squared, (alpha, phi, beta))
    sa, SA = bounds(1 - a)
    sb, SB = bounds(1 - b)
    ca, CA = bounds(a)
    cp, CP = bounds(p)
    cb, CB = bounds(b)
    assert cp * cb > CA and cb > CP * CA
    return sb * (cb - CP * CA) / (SA * (CP * CB - ca)), SB * (CB - cp * ca) / (
        sa * (cp * cb - CA)
    )


def measure():
    clocks = HERE.parent / "grazing/record.json"
    data = json.loads(clocks.read_text())
    assert data["survey_sha256"] == ray.sky.ring.digest(
        ray.sky.ring.survey.HERE / "ports.json"
    )
    _, _, _, digest, rims, first = ray.sky.detector()
    assert data["engine_sha256"] == digest
    hand = ray.sky.ring.hand
    rates = {}
    for key, panel in data["clocks"].items():
        i, j = map(int, key.split(" to "))
        assert panel["ports"] == [list(rims[i][0]), list(rims[j][0])]
        left, right = [
            hand.elapsed(bank, data["quadratures"]) for bank in panel["panels"]
        ]
        for x, y, home, away in [(i, j, left, right), (j, i, right, left)]:
            lo, hi = hand.divide_positive(away, home)
            rates[x, y] = [int(lo * 1e6), int(hi * 1e6) + 1]
    traces = {(i, j): first(i, j, 0) for i, j in permutations(rims, 2)}
    common = []
    all_ratios = []
    for o, a, b in permutations(rims, 3):
        if not all(traces[e] for e in permutations((o, a, b), 2)):
            continue
        v, w = ray.pair(traces, a, o, b)
        alpha = -v, w
        phi = ray.pair(traces, o, a, b)
        beta = ray.pair(traces, b, o, a)
        if min(*alpha, *phi, *beta) <= 0 or ray.defect(alpha, phi, beta) <= 0:
            continue
        lo, hi = upper(alpha, phi, beta)
        assert hi < 1 and 0 < hi - lo < F(1, 10**10)
        all_ratios.append((hi, o, a, b))
        if (a, b) in rates:
            common.append(
                dict(
                    stations=[o, a, b],
                    directions=[alpha, phi, beta],
                    first=[traces[p]["t"] for p in [(o, a), (a, b), (b, o)]],
                    ceiling_ppm=[int(lo * 10**6), int(hi * 10**6) + 1],
                    measured_ppm=rates[a, b],
                )
            )
    high, o, a, b = max(all_ratios)
    return dict(
        release=data["release"],
        manifests=data["manifests"],
        survey_sha256=data["survey_sha256"],
        engine_sha256=digest,
        clocks_sha256=ray.sky.ring.digest(clocks),
        positive=len(all_ratios),
        maximum_ppm_ceiling=int(high * 1e6) + 1,
        maximum_at=[o, a, b],
        matched=common,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(json.dumps(measure(), indent=2))
