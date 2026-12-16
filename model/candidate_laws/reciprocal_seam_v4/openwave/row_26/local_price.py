"""A deterministic energy bit from one exterior holder's own record."""

from fractions import Fraction as Fr
from itertools import combinations
import json
from math import gcd, log, pi, sqrt
from pathlib import Path

import numpy as np

from ..row_23.neutral_balance import A, B, ID, P, Q, WORDS, flat
from .crossing_bit import matched, launch_directions

OUT = Path(__file__).with_suffix(".json")
SHORT = (1, 2, 3, 5, 7, 8, 10)
FAIR = tuple(k for k in range(32) if (min(k, 31 - k) in (1, 3, 10, 11, 14, 15)))
GOAL = Fr(9, 128)
BASE = Fr(53, 160)


def histories(site, marks, phase=0):
    """Keep the first outcome. Branch on each observed label after its write."""
    x = np.diag([w[site - 1] // 4 for w in WORDS])
    branches = [ID if phase == 0 else B]
    for t in range(marks[-1] + 1):
        if t:
            g = (B, A)[(t - 1 + phase) % 2]
            branches = [g @ k for k in branches]
        if t in marks:
            branches = [p @ k for k in branches for p in (ID - x, x)]
    effects = np.array([k.conj().T @ k for k in branches])
    assert np.array_equal(effects.sum(axis=0), ID)
    return effects


def verify(site):
    for last, yes in ((3, SHORT), (4, FAIR)):
        e = histories(site, tuple(range(last + 1)))[list(yes)].sum(axis=0)
        assert Fr(float(e.trace().real)) / 20 == BASE
        assert (flat([256 * e - 9 * Q], 2**20) * matched()).is_zero()
    # Two independent return measurements determine the spatial profile.
    r1 = histories(site, (0, 1))[[0, 3]].sum(axis=0)
    r2 = histories(site, (0, 2))[[0, 3]].sum(axis=0)
    for error in (r1 - P[2] + P[1], 2 * r2 + 8 * P[2] - 5 * P[1]):
        assert (flat([error], 2**10) * matched()).is_zero()
    seq = histories(site, (0, 1, 2))
    yes9 = 9 * (seq[3] + seq[4]) + seq[2] + seq[5]
    assert (flat([2 * yes9 - Q], 2**12) * matched()).is_zero()
    assert Fr(float(yes9.trace().real)) / 180 == Fr(7, 30)
    for times in combinations(range(5), 2):
        pair = flat(histories(site, times), 2**20) * matched()
        with_price = flat([*histories(site, times), Q], 2**20) * matched()
        assert with_price.rank() > pair.rank()
    # Skip unread outcomes. If the first pair agrees, keep 0,1,2,4.
    # Otherwise keep only 0,1,3. This preserves the blank probability.
    a = histories(site, (0, 1, 2, 4))[[1, 14]].sum(axis=0)
    b = histories(site, (0, 1, 3))[[3, 4]].sum(axis=0)
    return a + b


def solutions(effects, symmetric):
    """Count nonconstant yes/no rules proportional to Q, including complements."""
    if symmetric:
        n = len(effects) // 2
        effects = effects[:n] + effects[::-1][:n]
    n = len(effects)
    assert n <= 16
    q = (flat([Q], 128) * matched()).tolist()[0]
    q = np.array(q, dtype=np.int64) // gcd(*q)
    pivot = next(i for i, z in enumerate(q) if z)
    h = flat(effects, 2**20) * matched()
    # Reject overflow before computing exact two-by-two minors.
    cap = max(abs(int(v)) for row in h.tolist() for v in row)
    assert 2 * n * cap * max(abs(int(v)) for v in q) < 2**62
    h = np.array(h.tolist(), dtype=np.int64)
    table = np.zeros((1, 4), dtype=np.int64)
    for v in h:
        table = np.concatenate([table, table + v])
    ok = (table[:, pivot] != 0) & np.all(
        table * q[pivot] == table[:, pivot, None] * q, axis=1
    )
    return int(ok.sum())


def schedules(site):
    by = {}
    for length in range(1, 5):
        for marks in combinations(range(5), length):
            vals = histories(site, marks)
            counts = [solutions(vals, s) for s in (False, True)]
            if any(counts):
                by["".join(map(str, marks))] = counts
    assert not any(count[1] for count in by.values())
    by["01234"] = [None, solutions(histories(site, range(5)), True)]
    return by


def sample_arms():
    out = []
    rng = np.random.default_rng(2026121682)
    arms = launch_directions()
    n = 2**38
    err = 2 * sqrt(log(2 * len(arms) * 2 * 3 * 2 / 0.01) / (2 * n)) + 2e-12
    for site in (2, 5):
        skipped = verify(site)
        for k, y in arms.items():
            rho = y / 2048
            q = float(np.vdot(Q, rho).real)
            probs = []
            for h in (
                histories(site, range(4))[list(SHORT)].sum(axis=0),
                histories(site, range(5))[list(FAIR)].sum(axis=0),
                skipped,
            ):
                blank = float(h.trace().real / 20)
                assert blank == float(BASE)
                delta = float(np.vdot(h, rho).real)
                yes = [int(rng.binomial(n, blank + s * delta / 2)) for s in (-1, 1)]
                assert abs((yes[1] - yes[0]) / n - delta) < err
                probs.append(dict(yes=yes, change=delta))
            assert all(abs(a["change"] - 9 * q / 256) < 1e-13 for a in probs[:2])
            out.append(dict(site=site, arm=k, mean_change=pi * q / 8, panels=probs))
    return dict(seed=2026121682, copies=n, simultaneous_99_error=err, rows=out)


def receipt():
    counts = schedules(2)
    assert counts == schedules(5)
    return dict(
        schedules=counts,
        short=[f"{x:04b}" for x in SHORT],
        invariant=[f"{x:05b}" for x in FAIR],
        intercept=str(BASE),
        slope_per_Q=str(GOAL / 2),
        samples=sample_arms(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
