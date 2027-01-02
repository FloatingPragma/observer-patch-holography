"""Compare single and double payouts with their returns. See SINGLE_LAGS.md."""

from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("two_gaps.py")))
A = T["A"]
HIGH, LOW = Q(98, 117), Q(391, 468)


def returns(key, words, r):
    books = A["P"]["decode"](words, key[0])
    flip = key[0]
    groups = [list(g) for _, g in groupby(books[23], lambda v: v > 0)]
    where = [i for i, g in enumerate(groups) if -40 in g]
    heard = T["L"]["launches"](words, flip).credits
    back = [38, 40][:: (-1 if flip else 1)]
    for k in range(-1, 2 * r - 1):
        j = 4 + 3 * k
        i = where[j - 1]
        double = k > 0 and k % 2 == 1
        if double:
            block = [[38, 10] if flip else [10, 38], [-40, -10], back, [-38, -40]]
        else:
            block = [[38], [-40], back, [-10, -38]]
        assert groups[i - 1 : i + 3] == block
        # 40 answers 23 at every third receipt starting with receipt 1.
        ordinal = books[40][: 2 * j].count(-23)
        assert sum(g.count(40) for g in groups[: i + 2]) == ordinal == k + 2
        assert heard[j - 1] == 10 + 9 * k + double
        assert sum(map(len, groups[: i + 1])) == 2 * heard[j - 1]
        assert books[40][2 * j - 2 : 2 * j] == [23, -23]
    assert len(where) == 6 * r


def tolerance(L):
    def band(beta, rho):
        return (beta - rho) / (1 + rho / L), (beta + rho) / (1 - rho / L)

    rho = Q(L, 936 * L + 783)
    meeting = band(HIGH, rho)[0]
    assert meeting == band(LOW, rho)[1]
    if L == 2:
        assert meeting == Q(87, 104) and rho == Q(2, 2655)
    # Positive even numerators at all odd gaps of at most 117.
    # For each denominator only the two adjacent even numerators can win.
    candidates = set()
    for m in range(1, 118, 2):
        s = 2 * ((LOW * m) // 2)
        for h in (s, s + 2):
            if h:
                a = Q(h, m)
                candidates.add((abs(a - LOW) / (1 + a / L), abs(a - LOW), a))
    err, offset, beta = min(candidates)
    assert beta == Q(66, 79) and offset == Q(1, 36972)
    assert err == Q(L, 36972 * L + 30888)
    assert band(LOW, err)[0] == beta
    if L == 2:
        assert err == Q(1, 52416)
    return err


def bound(words, rev, marks, L, p, q, beta, clip):
    unit = 3 * (p + q)
    raw = [
        p * j + q * (max(0, t - 121) if clip else t - 121)
        for j, t in enumerate(marks[1], 1)
    ]
    received = [Q(v - raw[3], unit) for v in raw]
    tail = len(received[::3]) - 2
    assert received[::3] == [-beta, *range(tail + 1)]
    x = (L + beta) / (L + 1)
    z = Q(1, 100)
    clock = [9 * k + (k > 0 and k % 2) for k in range(-1, L + 1)]
    ideal = [x * a / 9 for a in clock]
    lag = [t - c for t, c in zip(received[: 3 * (L + 2) : 3], ideal, strict=True)]
    assert min(lag) == 1 - 10 * x / 9 == lag[2]
    assert max(lag) == x - beta == L * (1 - x)
    width = max(lag) - min(lag)
    assert width == Q(19, 9) * x - (1 + beta) == (L - 1) + (Q(10, 9) - L) * x
    assert width + z < Q(26, 100)
    if L in (2, 10):
        assert (
            width
            == {
                HIGH: [Q(503, 3159), Q(2807, 11583)],
                LOW: [Q(505, 3159), Q(257, 1053)],
                Q(1): [Q(1, 9)] * 2,
            }[beta][int(L == 10)]
        )
    # The graph permits any strictly interleaving dates. Test that the
    # proposed launch dates interleave with all receipts as required.
    if L == tail:
        T["order"](words, rev, raw)

    def interleave(selected):
        launch = [t - z for t in received]
        launch[: 3 * len(selected) : 3] = selected
        assert all(
            c < t and (not i or received[i - 1] < c)
            for i, (c, t) in enumerate(zip(launch, received, strict=True))
        )

    interleave([c + min(lag) - z for c in ideal])
    if beta == LOW and tail >= 4:
        # Continue at the same slope beyond J. Only 1, 4 and J are constrained.
        rho = tolerance(L)
        drift = [rho * (1 - Q(k, L)) for k in range(tail + 1)]
        assert drift[L] == 0 and max(drift) - min(drift) < Q(1, 1000)
        dates = [-beta - z] + [k - z - t for k, t in enumerate(drift)]
        assert (dates[1] - dates[0]) / (dates[2] - dates[1]) == Q(66, 79)
        assert all(b - a == 1 + rho / L for a, b in zip(dates[1:], dates[2:]))
        interleave(dates)
    # Every vertex of the small box of lag errors fits this order.
    assert min(b - a for a, b in zip(received, received[1:])) > Q(1, 10)


def check():
    count = 0
    for key, _, *rows in A["read"]():
        for (_, n, _, _, _, e), words, marks in rows:
            if e:
                continue
            r = n // 20
            returns(key, words, r)
            for L in range(2, 2 * r, 2):
                tolerance(L)
                for p, q, beta in ((20, 19, HIGH), (79, 77, LOW)):
                    if r == 2:
                        a = 2 / (2 + beta)
                        assert Q(1, 2) < a < 1 and a * (1 + beta) == 2 - a
                        assert (beta.numerator % 2 == 0) == (beta == HIGH)
                    bound(words, key[0], marks, L, p, q, beta, True)
                    bound(words, key[0], marks, L, p, q, Q(1), False)
            count += 1
    assert count == 10
    print(
        "Ten original purchases. Matched returns, two tolerances and four price controls pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
