"""Exact moments, independent minimum-energy predictions and their clash."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[2]
RIM = BASE / "phase_transport/half_rate/independent_time/price_current/resting_pair/rim"
PHASE = run_path(str(RIM / "phase.py"))
R = PHASE["R"]
J = R["J"]


def period(word):
    return next(p for p in range(1, len(word) + 1) if word[p:] == word[:-p])


def forecast(word):
    early = word[:12]
    p = period(early)
    return p, tuple(early[k % p] for k in (12, 13))


def product(arm, pairs):
    """Conjugate the first pair and remove the original raw rotation.

    Gaussian integers only. No normalization or division by a later amplitude.
    """
    shift = (2, 1, 1, 2)[arm]
    a, b = pairs[0]
    result = []
    for k, (x, y) in enumerate(pairs):
        s, t = a * x + b * y, a * y - b * x
        result.append(((s, t), (t, -s), (-s, -t), (-t, s))[k * shift % 4])
    return result


def contrast(seq):
    a = [seq[0][0] - x for x, _ in seq]
    b = [-y for _, y in seq]
    assert a[0] == a[1] == b[0] == 0
    return (
        a[2]
        + a[4]
        - a[9]
        - a[10]
        + a[11]
        - 8 * b[1]
        + b[3]
        + b[5]
        + 2 * b[8]
        - b[9]
        + 2 * b[10]
        + 2 * b[11]
    )


def nested(bits, joint):
    p, q = period(bits), period(joint)
    r = (q + p - 1) // p
    # Every required hidden zero follows from a pair of different joint answers.
    for d in range(p, q, p):
        assert joint[d:] != joint[:-d]
    # Product clock. Level k of the local clock, level j of the hidden clock.
    n = p * r
    assert {r * k + j for k in range(p) for j in range(r)} == set(range(n))
    assert all(
        bits[t] == bits[t % p] and joint[t] == joint[t % n] for t in range(len(bits))
    )
    if n != q:
        assert len(bits) == q == 14
        # At the unrestricted joint minimum, each off-diagonal of a circulant
        # matrix commuting with the bit effect must vanish.
        assert all(bits[k:] + bits[:k] != bits for k in range(1, q))
        return p, q, Fraction(n - 1, n)


def run():
    chart, address = J["layout"](202, False)
    totals, prices, results, conflicts = Counter(), Counter(), Counter(), {}
    support = Counter()
    for site, arm, books in R["trials"]():
        words = {v: books[u] for v, u in address.items()}
        bits, flows = J["measure"](chart, words, 11)
        pairs = tuple((f[1], f[5]) for f in flows)
        assert len(pairs) == len(bits) == 14
        assert bits[:12] == PHASE["bits"](books[R["U"]])
        assert pairs[:12] == R["panel"](books)[0]
        seq = product(arm, pairs[:12])
        score = contrast(seq)
        good = pairs[:12] == R["EXPECTED"][arm]
        if good:
            assert score == 0 and len(set(seq)) == 1
        else:
            assert 1 <= score <= 4
        support[good] += 1
        for k, (x, y) in enumerate(seq):
            totals[arm, k, 0] += x
            totals[arm, k, 1] += y
        joint = tuple(zip(bits, pairs, strict=True))
        for w, label in ((bits, "U"), (joint, "both")):
            p, pred = forecast(w)
            results[label, arm] += int(pred == w[12:])
            assert (pred == w[12:]) == (period(w) == p)
        prices[period(bits[:12]), period(joint[:12])] += 1
        if (clash := nested(bits, joint)) is not None:
            conflicts[site, arm] = clash
        if (site, arm) == (62094, 3):
            assert pairs[:11] == R["EXPECTED"][3][:11]
            assert pairs[11:] == ((0, 0), (0, 0), (2, 0))
            assert (
                period(bits),
                period(joint[:11]),
                period(joint[:12]),
                period(joint),
            ) == (2, 2, 12, 14)
    assert support == {True: 80, False: 40}
    for arm, second, third in ((1, (29, -3), (33, -1)), (2, (29, -4), (34, -1))):
        assert [(totals[arm, k, 0], totals[arm, k, 1]) for k in range(4)] == [
            (30, 0),
            (30, 0),
            second,
            third,
        ]
    assert sum(n for (p, q), n in prices.items() if q > p) == 29
    for name, exact in (("U", [30, 24, 24, 28]), ("both", [4, 21, 21, 18])):
        assert [results[name, i] for i in range(4)] == exact
    assert Counter(conflicts.values()) == {
        (4, 14, Fraction(15, 16)): 6,
        (13, 14, Fraction(25, 26)): 2,
    }
    print("Constant product, rejected", support[True], support[False])
    print("Periods through S10", prices)
    print("Both later marks correct", results)
    print("Conflicting minima", conflicts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
