"""Estimate a strict-pair excitation from terminal charge counts alone."""

from hashlib import sha256
import json
from math import asin, hypot, log, sqrt

import numpy as np

from ....reciprocal_seam.electric import repair_terms
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector, WORK_PER_PHASE
from ...research.free_records.box import cli
from .formation_cost import HERE, MOUNT, PIN

SEED = 2026121381
N = 2**30
# At most 16 binary banks, simultaneous 99% under independent copy trials.
EPS = sqrt(log(32 / 0.01) / (2 * N)) + 1e-10


def bounds(bank):
    if len(bank) != 2 or sum(bank) != N or min(bank) < 0:
        raise ValueError("Require every attempted copy")
    x = bank[0] / N
    return [max(0, x - EPS), min(1, x + EPS)]


def span(xs):
    return [min(xs) - 1e-10, max(xs) + 1e-10]


def infer(first, unmarked):
    """Fit solely from one visit, assuming an odd strict release and short angle."""
    p = bounds(first)
    c = [q - 0.5 for q in bounds(unmarked)]
    if p[0] <= 0:
        raise ValueError("Unresolved exchange")
    r = span([a / b for a in c for b in p])
    t = span([hypot(1, x) for x in r] + ([1.0] if r[0] <= 0 <= r[1] else []))
    if sqrt(p[1]) * t[1] >= 1:
        raise ValueError("No resolved short angle")
    w = [asin(sqrt(a) * b) for a, b in zip(p, t, strict=True)]
    g = span([a / b for a in w for b in t])
    d = span([a * b for a in g for b in r])
    p2 = span([4 * a * (1 - b * h * h) for a in p for b in p for h in t])
    return dict(
        ratio=r,
        exchange=g,
        detuning=d,
        gap=span([2 * a for a in w]),
        unmarked=span([a + b for a in w for b in g]),
        marked=span(w),
        LU=span([a - b for a in w for b in d]),
        UL=span([a + b for a in w for b in d]),
        predicted_flip=p2,
        predicted_lower_V=span([0.5 + a * b for a in p2 for b in r]),
    )


def odd_contrast(p, q, m, r):
    """Infer minus the initial exchange expectation given calibrated d/g."""
    if not r or p[0][0] <= 0:
        raise ValueError("Need resolved signed detuning and exchange")
    c = [span([a - b for a in qa for b in ma]) for qa, ma in zip(q, m, strict=True)]
    return span(
        [
            (a - (v / u - 2) * b) / (2 * r * w)
            for a in c[1]
            for b in c[0]
            for u in p[0]
            for v in p[1]
            for w in p[0]
        ]
    )


def prepare(owners, f):
    a, b = owners
    assert a < b
    s = Sector(((a, b),), {a: 5, b: 4}, (f,))
    assert s.exterior == (-3 - f, f) and s.words == ((5, 4), (4, 5))
    terms = repair_terms(6, 0, f)
    branches = {}
    for term in terms:
        j = s.words.index((term.left, term.right))
        assert s.fluxes[j] == (term.flux,)
        branches.setdefault(term.collar, np.zeros(2))[j] += float(term.amplitude)
    assert len(branches) == 2
    assert all(np.array_equal(y, [-0.5, 0.5]) for y in branches.values())
    return s, next(iter(branches.values())) * sqrt(2)


def trial(rng, owners, f):
    s, v = prepare(owners, f)
    sharp = np.eye(2)

    def price(y):
        return s.work(y, (0,))["total"] / WORK_PER_PHASE

    delta = price(v) - sum(price(z) for z in sharp) / 2

    def bank(p):
        n = int(rng.binomial(N, round(float(p), 12)))
        return [n, N - n]

    def lower(y, n):
        return abs(s.evolve(n, y)[1]) ** 2

    def at(n):
        # Mark L at release on the reference copies. Retain BOTH initial outcomes.
        a, b = [lower(z, n) for z in sharp]
        return dict(
            flip=bank((a + 1 - b) / 2),
            marked=bank((a + b) / 2),
            unmarked=bank(lower(v, n)),
            opposite=bank(lower(abs(v), n)),
        )

    first, second = at(1), at(2)
    r = (6 * f + 9) / (2 * PHASE_DENOMINATOR * RATE)

    def banks(k):
        return [bounds(stop[k]) for stop in (first, second)]

    return dict(
        f=f,
        first=first,
        second=second,
        inferred=infer(first["flip"], first["unmarked"]),
        mean_difference=delta,
        minus_exchange={
            k: odd_contrast(banks("flip"), banks(k), banks("marked"), r)
            for k in ("unmarked", "opposite")
        },
    )


def read(mounted=False):
    path = HERE.parent / "slice202"
    archive = MOUNT if mounted else path / "receipts/level202-r13952"
    assert sha256((archive / "manifest.json").read_bytes()).hexdigest() == PIN
    raw = (path / "long_13952.json").read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == PIN
    source = next(e for e in data["examples"] if e["panels"][0] == "panel_06")
    a, b, _ = source["owners"]
    assert source["birth"][0::3] == [a, b] and source["birth"][1::3] == [2, 0]
    rng = np.random.default_rng(SEED)
    return dict(
        run=data["run"],
        manifest_sha256=PIN,
        archive_sha256=sha256(raw).hexdigest(),
        owners=[a, b],
        seed=SEED,
        trials_per_bank=N,
        error=EPS,
        integer_floor=RATE + hypot(RATE, 1 / 72),
        cases=[trial(rng, (a, b), f) for f in (0, -1)],
    )


if __name__ == "__main__":
    cli(read, __file__)
