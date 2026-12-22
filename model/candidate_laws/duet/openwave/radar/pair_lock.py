"""Can halves created on one contact be read at two separated receivers?"""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
import json
from math import log, log1p, prod

import numpy as np
from scipy.stats import binomtest

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import erasure, partition

PATH = (0, 1, 2, 9, 18, 13)
RING = PATH + (14, 10, 11, 16, 7, 4)
APPROACH = ((5, 1), (8, 18))
GATES = ((1, 2), (18, 9))
HALF = Q(1, 2)


def opening(g, s, t):
    loads = np.ones(20, dtype=int)
    loads[list(RING[::2])] += [s, -s, s, -s, s, -s]
    loads[[5, 8, 3, 15]] += [t, t, -t, -t]
    x = law.ExponentialRepair(loads, *g)
    x.reserve2[[5, 8]] = 10
    x.energy2 = x.total()
    x.check()
    x.hands[:] = np.eye(5)[4]
    return x


def meet(x, h, j, setting):
    op = event(x, sorted((h, j)), setting)
    count = int(x.load[h] != 1) + int(x.load[j] != 1)
    if (
        x.load[h] == x.load[j]
        or count == 1
        and x.load_branch(op.index, setting)[0] == x.load[min(h, j)]
    ):
        count = 0
    rec, _ = x.compare(op, Branch([0, 0] + [0] * count + [4] * count))
    assert rec["outcome"] in ("quiet", "odd", "strict")
    assert all(np.linalg.norm(x.hands[k, 3:]) > 1 - 1e-12 for k in (h, j))
    return rec["outcome"]


def move(x, h, j):
    assert x.load[h] != 1 and x.load[j] == 1
    result = meet(x, h, j, int((h > j) != (x.load[h] == 0)))
    assert result == "odd"
    assert x.load[h] == 1 and x.load[j] != 1


def gates(x, beta):
    start = deepcopy(x)
    for h, j in APPROACH:
        move(x, h, j)
    pre = [erasure.rate(x, h) for h, j in GATES]
    for h, j in GATES:
        move(x, h, j)
    post = [erasure.rate(x, j) for h, j in GATES]
    # An actual common question to the two equal probe signs. Keep all four
    # answers before selection of any refund. No detector or price change.
    weights = {}
    for answer in product((0, 1), repeat=2):
        clone = deepcopy(x)
        rec, reports = clone.compare(event(clone, (2, 9), 0), Branch(answer))
        assert rec["outcome"] == ("quiet" if not any(answer) else "waiting")
        weights[answer] = prod(
            u["probabilities"][i] for u, i in zip(reports, answer, strict=True)
        )
    assert abs(sum(weights.values()) - 1) < 1e-12
    assert abs(weights[1, 1] - prod(1 - p for p in post)) < 1e-12
    # No field labels, movements at the source or work tags enter this inversion.
    costs = [2 * log(y / z) / beta for y, z in zip(post, pre, strict=True)]
    for h, j in reversed(APPROACH + GATES):
        move(x, j, h)
    for key in ("reserve2", "electric", "load"):
        assert np.array_equal(getattr(start, key), getattr(x, key))
    return costs, pre, post, float(weights[1, 1])


def thresholds(x):
    panels = []
    for _ in range(3):
        for h, j in ((5, 15), (8, 17)):
            partition.half(x, h, j)
        start = deepcopy(x)
        for h, j in APPROACH:
            move(x, h, j)
        allowed = []
        for h, j in GATES:
            op = event(x, sorted((h, j)), int((h > j) != (x.load[h] == 0)))
            rec, _ = x.compare(op, Branch([0, 0, 0, 4]))
            assert rec["outcome"] in ("odd", "insufficient_reserve")
            moved = rec["outcome"] == "odd"
            assert (x.load[h] == 1) == moved
            allowed.append(moved)
            if moved:
                move(x, j, h)
        for h, j in reversed(APPROACH):
            move(x, j, h)
        for key in ("reserve2", "electric", "load"):
            assert np.array_equal(getattr(start, key), getattr(x, key))
        panels.append(allowed)
    return panels


def close(x, from_right, beta, s):
    # Which complementary pattern on the other arc will empty the entire ring?
    y = deepcopy(x)
    for n in (3, 4, 5):
        a, b = RING[2 * n : 2 * n + 2]
        take = bool(from_right) != (n % 2 == 1)
        bit = int((a > b) != (s * (-1) ** n < 0))
        meet(y, a, b, bit if take else 1 - bit)
    paid = []
    for a, b in ((13, 14), (10, 11), (16, 7), (4, 0)):
        before = partition.rates(y, (a, b))
        meet(y, a, b, 0)
        bill = sum(np.log(partition.rates(y, (a, b)) / before)) / beta
        assert abs(bill - round(bill)) < 1e-11
        paid.append(round(bill))
    empty = bool(np.all(y.load[list(RING)] == 1))
    if empty:
        assert y.electric @ y.electric == 6
        assert sum(y.reserve2) == 2 * 19 * 18 + 20
    return empty, paid


def native(g, s, t, beta):
    # After three disjoint contacts we require both interior pairs to clear.
    cases = []
    for word in product((0, 1), repeat=3):
        x = opening(g, s, t)
        for (h, j), bit in zip(((0, 1), (2, 9), (18, 13)), word, strict=True):
            meet(x, h, j, bit)
        # Clearing is independent of the settings on these last two contacts.
        if any(x.load[h] + x.load[j] != 2 for h, j in GATES):
            continue
        for extra in product((0, 1), repeat=2):
            y = deepcopy(x)
            for (h, j), bit in zip(GATES, extra, strict=True):
                meet(y, h, j, bit)
            assert all(y.load[k] == 1 for k in PATH[1:-1])
            shares = [int((y.load[k] - 1) * s) for k in (13, 0)]
            assert sorted(shares) == [0, 1]
            costs, pre, post, waits = gates(y, beta)
            recovered = [(u - 1) / (2 * s * t) for u in costs]
            np.testing.assert_allclose(recovered, shares, rtol=0, atol=1e-11)
            panel = thresholds(y)
            assert panel == [[round(c) <= k for c in costs] for k in (2, 1, 0)]
            if s == t:
                # An approval test alone locates the remaining sign.
                assert all(
                    [int(not answer) for answer in pair] == shares for pair in panel[:2]
                )
            else:
                assert [int(u) for u in panel[2]] == shares
            empty, paid = close(y, recovered[0] > 0.5, beta, s)
            wrong, _ = close(y, recovered[0] < 0.5, beta, s)
            assert (
                empty
                and not wrong
                and paid == ([-1, 0, -1, 0] if shares[0] else [0, -1, 0, -1])
            )
            cases.append(
                dict(
                    word=word + extra,
                    pre=pre,
                    post=post,
                    bills=costs,
                    shares=shares,
                    open=panel,
                    terminal=paid,
                    joint_wait=waits,
                )
            )
    assert len(cases) == 8 and sum(x["shares"][0] for x in cases) == 4
    return cases


def price(u, residue):
    # Exact values on integers and their midpoints. Nothing else is rounded.
    left = u // 1
    if u == left:
        return Q(left**2)
    assert u - left == HALF
    return left * (left + 1) + residue


def debit(q, r, m, n, z, h, w, swap=False):
    assert m + n == q + r
    old = (r, q) if swap else (q, r)
    edge = price(z + m - q, w) - price(z, w)
    return tuple(
        2 * (price(x, h) - price(y, h)) + edge for x, y in zip((m, n), old, strict=True)
    )


def local(h, w):
    # A representative of each edge residue suffices. Adding any integer to
    # either writing changes its price by an integer.
    moves = locked = quarters = 0
    levels = [Q(i, 2) for i in range(-2, 3)]
    for q, r, z, swap in product(levels, levels, (Q(0), HALF), (False, True)):
        for m, n in ((q, r), (r, q), ((q + r) / 2, (q + r) / 2)):
            if m.denominator == 4:
                # An equal midpoint at both homes would give these debits
                # a noninteger difference, regardless of either new price.
                assert m == n and (2 * (price(q, h) - price(r, h))).denominator > 1
                quarters += 1
                continue
            bills = debit(q, r, m, n, z, h, w, swap)
            if not all(x.denominator == 1 for x in bills):
                continue
            moves += 1
            old = (r, q) if swap else (q, r)
            change = [
                int(a.denominator == 2) - int(b.denominator == 2)
                for a, b in zip((m, n), old, strict=True)
            ]
            diff = int((z + m - q).denominator == 2) - int(z.denominator == 2)
            assert change == [diff, diff]
            locked += int(diff != 0)
    return dict(admitted=moves, flips=locked, quarter_refusals=quarters)


def alternate(h, w):
    # Exact attempted midpoints on the first arc, then its complement.
    # All edges start blank. Leave each price at its home for averaging.
    q = list(map(Q, (1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0)))
    reserve = [Q(38) for _ in q]
    bills = []
    writing = {}
    for k in (0, 2, 4, 1, 3, 6, 8, 10, 5, 7, 9, 11):
        j = (k + 1) % 12
        v = (q[k] + q[j]) / 2
        payment = debit(q[k], q[j], v, v, Q(0), h, w)
        if not all(b.denominator == 1 for b in payment):
            return dict(completed=len(bills), blocked=[str(b) for b in payment])
        for i, a in zip((k, j), payment, strict=True):
            reserve[i] -= a
            assert reserve[i] >= 6
        bills.append(payment)
        writing[k] = q[k] - v
        q[k] = q[j] = v
        if k == 3:
            assert q[:6] == [HALF, 0, 0, 0, 0, HALF]
            assert writing[1] == -writing[3] == HALF
            # Intact gate tests plus refund. A probe with reserve 5 spends
            # one half in approach, leaving nine halves at its entrance.
            assert min(reserve[:6]) >= 9
            probes = {}
            for t in (1, -1):
                cost = price(HALF + t, w) - price(HALF, w)
                assert cost.denominator == 1
                assert price(HALF, w) - price(HALF + t, w) == -cost
                assert 9 - cost >= 6
                probes[str(t)] = [int(cost), [p - cost >= 6 for p in (8, 7, 6)]]
    assert not any(q) and sum(reserve) == 12 * 38
    assert sum(price(u, w) for u in writing.values()) == 6
    return dict(
        completed=len(bills),
        probes=probes,
        departures=[str(writing[k]) for k in range(12)],
    )


def pooled(g, rows):
    # Both reference probabilities are independent of the ring, with the
    # same pair of receivers and upper readiness. One real half changes hands.
    x = law.ExponentialRepair(np.ones(20, dtype=int), *g)
    x.hands[:] = np.eye(5)[4]
    x.reserve2.fill(9)
    x.energy2 = x.total()
    x.check()

    def both_wait():
        y = deepcopy(x)
        _, replies = y.compare(event(y, (2, 9), 0), Branch([1, 1]))
        return float(prod(u["probabilities"][1] for u in replies))

    equal = both_wait()
    partition.half(x, 2, 9)
    extreme = both_wait()
    actual = [
        rec["joint_wait"]
        for row in rows
        if row["source"] != row["probe"]
        for rec in row["records"]
    ]
    assert len(actual) == 16 and all(abs(v - extreme) < 1e-12 for v in actual)
    assert equal > extreme
    # Independent aggregate draws. Even the pooled experiment is binomial
    # since every retained native stratum has the same conditional rate.
    n = 2**23
    rng = np.random.default_rng(202612220711)
    table = {}
    for name, p in (
        ("whole", extreme),
        ("half", equal),
        ("pooled", sum(actual) / len(actual)),
    ):
        k = int(rng.binomial(n, p))
        interval = binomtest(k, n).proportion_ci(1 - 0.01 / 3, method="exact")
        table[name] = dict(
            rate=p, count=k, lo=float(interval.low), hi=float(interval.high)
        )
    a, b, y = table["whole"]["lo"], table["half"]["lo"], table["pooled"]["hi"]
    assert a < y < b
    return dict(trials=n, table=table, upper=(y - a) / (b - a))


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    g = law.graph()
    x = opening(g, 1, 1)
    r = erasure.rate(x, 1)
    partition.half(x, 0, 1)
    after = erasure.rate(x, 1)
    beta = 2 * log(r / after)
    assert beta > 0
    assert min(r, after) > 0.34
    error = -4 * log1p(-0.0001 / 0.34)
    assert 4 * error / (beta - error) < 0.08
    rows = [
        dict(source=s, probe=t, records=native(g, s, t, beta))
        for s, t in product((1, -1), repeat=2)
    ]
    whole = alternate(Q(1, 4), Q(1, 4))
    stuck = alternate(Q(1, 3), Q(1, 3))
    free = alternate(Q(1, 4), HALF)
    assert whole == dict(completed=0, blocked=["-5/4", "3/4"])
    assert stuck == dict(completed=3, blocked=["-1/3", "-1/3"])
    assert free["completed"] == 12 and free == alternate(Q(3, 4), HALF)
    assert free["probes"] == {
        "1": [2, [True, False, False]],
        "-1": [0, [True, True, True]],
    }
    local_checks = [local(w, w) for w in (Q(1, 3), Q(2, 3))]
    assert all(y["flips"] > 0 for y in local_checks)
    for row in rows:
        control = free["probes"][str(row["source"] * row["probe"])]
        for rec in row["records"]:
            assert min(rec["pre"] + rec["post"]) > 0.34
            assert abs(sum(rec["bills"]) - 2 * control[0]) < 1e-11
            if row["source"] == row["probe"]:
                assert all(sum(p) == 1 for p in rec["open"][:2])
                assert all(
                    sum(p) != 2 * int(b)
                    for p, b in zip(rec["open"][:2], control[1][:2], strict=True)
                )
            else:
                assert sum(rec["open"][2]) == 1 and control[1][2]
    return dict(
        slope=beta,
        pooled=pooled(g, rows),
        bill_error=4 * error / (beta - error),
        words=sum(len(x["records"]) for x in rows),
        branches=rows,
        quadratic=whole,
        paired=stuck,
        separated=free,
        local=local_checks,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
