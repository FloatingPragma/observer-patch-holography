"""Read the balances at fixed delays. Withhold the resting panels until comparison."""

import gzip
from hashlib import sha256
from itertools import product
import json
from math import asin, exp, fsum, log, log1p, pi, sin, sqrt

from scipy.stats import beta

from . import read, weigh

STOPS = (1, 2, 4, 8, 16, 32, 63, 64, 127, 128)
POSTS = (0, 2, 16)
SPLITS = (0, 4, 8)
SHOTS = 512


def union(parts):
    out = []
    for a, b in sorted(parts):
        if a > b:
            continue
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return out


def bounds(n, k):
    """Enumerate all monotone lobes of sin²(n x) on the principal half-band."""
    if n not in STOPS or not 0 <= k <= SHOTS:
        raise ValueError("Invalid stop or count")
    tail = 0.01 / (2 * len(STOPS) * len(POSTS) * len(SPLITS))
    a = asin(sqrt(beta.ppf(tail, k, SHOTS - k + 1))) if k else 0.0
    b = asin(sqrt(beta.isf(tail, k + 1, SHOTS - k))) if k < SHOTS else pi / 2
    pieces = []
    for j in range(n):
        low, high = (pi / 2 - b, pi / 2 - a) if j % 2 else (a, b)
        pieces.append(
            (
                max(0.0, (j * pi / 2 + low) / n - 1e-12),
                min(pi / 2, (j * pi / 2 + high) / n + 1e-12),
            )
        )
    return union(pieces)


def infer(groups):
    """The detector sees a pair of balances for each shot and the dial setting."""
    if tuple(n for n, receipts in groups) != STOPS:
        raise ValueError("Missing or repeated instrument")
    angles = [(0.0, pi / 2)]
    paid = []
    for n, receipts in groups:
        if len(receipts) != SHOTS or any(r not in ([0, 0], [-1, 1]) for r in receipts):
            raise ValueError("Invalid bank record")
        k = sum(r[1] for r in receipts)
        paid.append(k)
        angles = union(
            (max(a, x), min(b, y)) for (a, b), (x, y) in product(angles, bounds(n, k))
        )
    return dict(paid=paid, angles=angles)


def difference(first, ref):
    return union(weigh.subtract(a, b) for a, b in product(first, ref) if a[1] >= b[0])


def ratios(first, ref):
    # A null reference leaves the upper end unbounded. Store that endpoint as null.
    if not first or not ref or ref[-1][1] == 0:
        return []
    parts = union(
        (sin(a / 32) / sin(y / 32), sin(b / 32) / sin(x / 32) if x else float("inf"))
        for (a, b), (x, y) in product(first, ref)
        if y
    )
    return [(lo, hi if hi < float("inf") else None) for lo, hi in parts]


def contains(parts, value):
    return any(lo <= value and (hi is None or value <= hi) for lo, hi in parts)


def inverse(rows):
    panels = {}
    for d, split, prep, groups in rows:
        result = infer([(n, [r[4] for r in records]) for n, records in groups])
        assert all(r[0] == n for n, records in groups for r in records)
        result.update(
            d=d,
            split=split,
            **weigh.audit(prep, d, [r for _, records in groups for r in records])
        )
        panels[d, split] = result
    assert len(rows) == len(panels) == 9 and set(panels) == set(product(POSTS, SPLITS))
    rest = {}
    changes = []
    for d, s in product(POSTS, SPLITS[1:]):
        parts = difference(panels[d, s]["angles"], panels[d, 0]["angles"])
        rest[d, s] = dict(d=d, split=s, angles=parts, zero=contains(parts, 0.0))
        if d:
            change = ratios(parts, rest[0, s]["angles"])
            target = exp(-d / 64)
            changes.append(
                dict(
                    d=d,
                    split=s,
                    ratios=change,
                    expected=target,
                    agrees=contains(change, target),
                    unchanged=contains(change, 1.0),
                )
            )
    return dict(panels=list(panels.values()), rest=list(rest.values()), changes=changes)


def calibration(d, s, mode):
    """Uniform-post calculation used only in the retrospective lottery comparison."""

    def alpha(q):
        return asin(exp((3 + sqrt(5) - q) / 64))

    lam = sqrt(5) / 3 if mode else 1.0
    price = sin((alpha(14 - s) - alpha(14 + s)) / 2) ** 2
    kinetic = (1 - lam) * sin(alpha(14)) ** 2 / 2
    return 32 * asin(exp(-d / 64) * sqrt(price + kinetic) / 16)


def lottery(nu):
    return fsum(2 * sin(n * nu) ** 2 / (4 * n * n - 1) for n in range(1, 257))


def linear_fit(panels):
    data = [(calibration(p["d"], p["split"], p["mode"]), p["paid"]) for p in panels]
    assert len(data) == 18 and all(k == 0 for x, k in data if x == 0)
    # The linear log likelihood is concave. Include the two endpoint cases.
    lo, hi = 0.0, 1 / max(x for x, k in data)
    for _ in range(60):
        c = (lo + hi) / 2
        if c in (lo, hi):
            break
        score = fsum(k / c - (weigh.COUNT - k) * x / (1 - c * x) for x, k in data)
        if score > 0:
            lo = c
        else:
            hi = c

    def likelihood(prob):
        terms = []
        for x, k in data:
            p = prob(x)
            if (k and p <= 0) or (k < weigh.COUNT and p >= 1):
                return -float("inf")
            if k:
                terms.append(k * log(p))
            if k < weigh.COUNT:
                terms.append((weigh.COUNT - k) * log1p(-p))
        return fsum(terms)

    best, c = max((likelihood(lambda x: x * t), t) for t in (lo, hi))
    return dict(coefficient=c, lottery_gain_nats=likelihood(lottery) - best)


def report():
    raw = gzip.decompress((read.BASE / "delays.json.gz").read_bytes())
    result = inverse(json.loads(raw))
    result["sha256"] = sha256(raw).hexdigest()
    prior = json.loads((read.BASE / "weigh.json").read_bytes())
    clocks = {
        (p["d"], p["split"]): p["clock"] for p in prior["panels"] if p["mode"] == 0
    }
    for r in result["rest"]:
        clock = clocks[r["d"], r["split"]]
        r.update(
            clock=clock,
            agrees=any(weigh.overlap(piece, clock) for piece in r["angles"]),
        )
    result["retrospective"] = linear_fit(prior["panels"])
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = json.loads(json.dumps(report(), allow_nan=False))
    path = read.BASE / "resolved.json"
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    for group in ("rest", "changes"):
        for row in result[group]:
            print(row)
    print(result["retrospective"])
    print({k: sum(r[k] for r in result["panels"]) for k in ("transfers", "waits")})


if __name__ == "__main__":
    main()
