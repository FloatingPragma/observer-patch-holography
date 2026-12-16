"""Two interior vacancies and a two-copy exchange-sign comparison."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np

from . import moving_ten as guide

OUT = Path(__file__).with_suffix(".json")
BITS = np.array([i.bit_count() for i in range(512)], np.int16)
# Twice an upper bound on 1/(1-(5/7)^d), 99 means no rule.
COST = np.array([99, 7, 5, 4, 3, 3, 3, 3, 3, 3], np.int8)


def groups(phases):
    """Nine positions, each step 1 or 2. Group by bond and idle counts."""
    n = len(phases) + 1
    steps = 1 + ((np.arange(256)[:, None] >> np.arange(8)) & 1)
    offsets = np.c_[np.zeros(256, int), np.cumsum(steps, axis=1)]
    i, j = np.nonzero(offsets[:, [-1]] + np.arange(n) < n)
    pos = (offsets[i] + j[:, None]).astype(np.int16)
    tables = []
    for phase in range(7):
        left = np.array([p == phase for p in phases] + [False])
        assert not np.any(left[:-1] & left[1:])
        right = left[pos - 1]  # False sentinel for position zero.
        box = pos - right
        # Encode the sorted collapsed list without collisions.
        step = np.diff(box, axis=1)
        assert np.min(step) >= 0 and np.max(step) <= 3
        key = (box[:, 0].astype(np.int64) << 16) + step @ (4 ** np.arange(8))
        _, idx, count = np.unique(key, return_inverse=True, return_counts=True)
        idx = idx.ravel().astype(np.int32)
        edge = np.ones(len(pos), bool)
        singles = left[box] & np.c_[edge, step != 0] & np.c_[step != 0, edge]
        turn = (right @ (1 << np.arange(9))).astype(np.int16)
        mask = (singles @ (1 << np.arange(9))).astype(np.int16)
        total = np.zeros(len(count), np.int16)
        total[idx] = 1 << BITS[mask]
        assert np.all(total >= count)
        tables.append((idx, turn, mask, total > count))
    return pos, tables


def eliminate(tables, rounds=22):
    """For each deletion choose one incident matching and its forced bits."""
    n = len(tables[0][0])
    age = np.full((7, n), 99, np.int16)
    rule = np.zeros_like(age, np.int8)
    forced = np.zeros_like(age)
    for r in range(1, rounds + 1):
        for i, (idx, turn, mask, outside) in enumerate(tables):
            j = (i + 1) % 7
            # The two lists at the start of the round, even for ties.
            lhs, rgt = age[i] >= r, age[j] >= r
            u = np.flatnonzero(lhs | rgt)
            block = idx[u]
            a = np.bincount(idx[lhs], minlength=len(outside)) > 0
            b = np.bincount(idx[rgt], minlength=len(outside)) > 0
            left = np.zeros(len(outside), np.int16)
            right = left.copy()
            np.bitwise_or.at(left, block, ~turn[u])
            np.bitwise_or.at(right, block, turn[u])
            fixed = mask[u] & ~(left[block] & right[block])
            cost = np.where(a[block] & b[block], COST[BITS[fixed]], 2)
            for sign, t in ((1, i), (-1, j)):
                take = (age[t, u] >= r) & (
                    cost < np.where(age[t, u] > r, 99, abs(rule[t, u]))
                )
                v = u[take]
                forced[t, v] = np.where(cost[take] == 2, 0, fixed[take])
                rule[t, v] = sign * cost[take]
                age[t, v] = r
    return age, rule, forced


def certificate(tables, age, rule, forced):
    """Substitute the chosen upper bounds backward. All coefficients dyadic."""
    root = 22  # Immediately after A on a clock starting at pre-A.
    depth = int(age[root % 7].max())
    assert depth == 22
    unit = 1 << depth
    pending = defaultdict(lambda: np.zeros(age.shape[1], np.int64))
    pending[root][:] = unit
    wide = {}
    for r in range(depth, 0, -1):
        for t in list(pending):
            p, w = t % 7, pending[t]
            take = np.flatnonzero((age[p] == r) & (w > 0))
            for side in (0, 1):
                a = take[(rule[p, take] < 0) == side]
                if not len(a):
                    continue
                idx, turn, _, outside = tables[(t - side) % 7]
                bits = np.zeros(len(outside), np.int16)
                value = bits.copy()
                bits[idx[a]] = forced[p, a]
                value[idx[a]] = turn[a] & forced[p, a]
                # For nonempty lists only the opposite orientations cost.
                opp = (bits[idx] == 0) | ((turn & bits[idx]) != value[idx])
                assert np.all(w[a] % 2 == 0) and w[a].max() < 2**55
                for endpoint in (0, 1):
                    b = t - side + endpoint
                    cost = abs(rule[p, a]) - 2 * int(endpoint == side)
                    coeff = np.zeros(len(outside), np.int64)
                    np.maximum.at(coeff, idx[a], (w[a] // 2) * cost)
                    prior = np.flatnonzero((age[b % 7] < r) & opp)
                    pending[b][prior] += coeff[idx[prior]]
                    key = (b, endpoint)
                    if key not in wide:
                        wide[key] = np.zeros(np.count_nonzero(outside), np.int64)
                    wide[key] += coeff[outside]
                    assert pending[b].max() < 2**55 and wide[key].max(initial=0) < 2**55
            w[take] = 0
    assert all(not v.any() for v in pending.values())
    weights = Counter({root: unit})
    for (t, _), v in wide.items():
        weights[t] += int(v.max(initial=0))
    support = [t for t in weights if weights[t]]
    lo, hi = min(support), max(support)
    factor = gcd(unit, *weights.values())
    return unit // factor, lo, [weights[t] // factor for t in range(lo, hi + 1)]


def single(odd, m):
    a = Fraction(m, 447 + m)
    return (2 * odd - a) / (1 - 2 * a)


def double(both_odd, internal, s):
    a, b = Fraction(2, 449), Fraction(2, 449 * 448)
    return (4 * both_odd - b - (a - b) * s + 2 * b * internal) / (1 - 4 * a + 2 * b)


def report():
    sites, phases = guide.route()
    pos, tables = groups(phases)
    age, rule, forced = eliminate(tables)
    unit, start, w = certificate(tables, age, rule, forced)
    return dict(
        path_sha256=sha256(guide.SOURCE.read_bytes()).hexdigest(),
        endpoints=[sites[0], sites[-1]],
        patterns=len(pos),
        remaining_post_A=[int(np.count_nonzero(age[1] > r)) for r in range(23)],
        first_stop=start,
        weights=w,
        unit=unit,
        randomized_floor=str(Fraction(unit, sum(w))),
        mean_floor=str(Fraction(unit, 7 * max(sum(w[i::7]) for i in range(7)))),
        P_omitted_sign_error=str(double(0, 1, 0) - double(0, 0, 0)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
