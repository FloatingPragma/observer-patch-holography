"""Two path currents at the three probes of the sponsored ring."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "continuing.py"))
U = C["U"]
NEAR = C["S"]["P"]["NEAR"]


def counts(cuts, books, k):
    """Use 23's two pasts. k already excludes the 4s shift."""
    old, new = [cuts[4][j][2] for j in (k, k + 1)]
    upper = lower = total_a = total_b = 0
    for i in range(1, 7):
        for d in books[i][old[i] : new[i]]:
            if d >= 3:
                continue
            dest = NEAR[i][d]
            sign = int(dest == U[1 + i % 6]) - int(dest == U[1 + (i - 2) % 6])
            if U[i] == 38 or dest == 38:
                upper += sign
                total_a += abs(sign)
            else:
                lower += sign
                total_b += abs(sign)
    assert upper + lower == C["window"](cuts, k, 1)[1][0]
    return upper, lower, total_a, total_b


def paths(cuts, books, k=77):
    """Signed path sums, with the shift removed from k."""
    return counts(cuts, books, k)[:2]


def transfer(choices, x):
    """Check the two earlier moments, then the third law and its parity control."""
    assert set(choices) == set(product((0, 1), repeat=3))
    words = list(choices.values())
    assert x in (0, 4)
    active = 4 - x
    # F=1[Q=1] is a blank. Restrict the calibration to the first two readings.
    assert all(q in (1, active) for w in words for q in w[:2])
    assert Counter(w[:2] for w in words) == Counter(
        {p: 2 for p in product((active, 1), repeat=2)}
    )
    # Positive transfer now predicts a fair next reading conditional on any pair.
    assert Counter(words) == Counter(product((active, 1), repeat=3))
    assert Counter(words) == Counter(w[::-1] for w in words)
    assert Counter(w[:2] for w in words) == Counter(w[1:] for w in words)
    cov = []
    mean = Q(1 + active, 2)
    for i in range(3):
        cov.append(sum((w[0] - mean) * (w[i] - mean) for w in words) / 8)
    assert cov == [Q((1 - active) ** 2, 4), 0, 0]

    rival = [word for b, word in choices.items() if sum(b) % 2 == 0]
    assert len(rival) == 4 and Counter(rival) == Counter(w[::-1] for w in rival)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        assert Counter((w[i], w[j]) for w in rival) == Counter(
            product((active, 1), repeat=2)
        )
    for group, expected in ((words, 0), (rival, Q(-1, 2))):
        # Reflect the outer signs while retaining the central selection.
        f = sum(
            (2 * (q0 == 1) - 1) * (2 * (q2 == 1) - 1) for q0, q1, q2 in group if q1 != 1
        )
        assert Q(f, len(group)) == expected


def read(row, uneven, first):
    p, s, a, c, n, bits, log, raw, report, *_ = row
    books = tuple(map(bytes.fromhex, raw))
    cuts = C["capture"](p, s, books)
    links = C["G"]["P"]["G"]["ROUTES"](p, books)
    early = cuts[1][73][1] - 1
    x = C["window"](cuts, 72, 1)[0][0] ** 2
    assert x in (0, 4)
    # Compare to 10's separate reading only after taking the early square.
    g = C["S"]["sample"](books[5], 10, 54 + 3 * s, check_rates=True)
    assert x == 2 * (3 - g)
    hit = first(books, links, early, 1)[4]
    assert hit in (113 + 6 * s, 114 + 6 * s)
    assert cuts[4][77][2][1] > early
    for h, i in ((8, 1), (23, 4)):
        t = [where for u, where, _ in log if u == h][-3]
        boundary = 76 if h == 8 else 77 + int(bits[0])
        assert cuts[i][boundary][1] == t
        assert cuts[i][boundary][2][1] > early

    result = []
    for i, b in enumerate(map(int, bits)):
        if not uneven:
            dt = (4 * n - 1) * i
            dr = 2 * n * i
        else:
            dt = ((0, 7, 30), (0, 21, 34))[n][i]
            dr = ((0, 4, 16), (0, 12, 18))[n][i]
        k = 77 + dt
        r = 42 + 2 * s + dr
        u, v, gross_a, gross_b = counts(cuts, books, k)
        total = (u + v) ** 2
        expected = 4 - x if b else 1
        z = report[0][r - 1] - (r - 2)
        if uneven and n and i:
            result.append((total != expected, int(total == 0) != z))
            continue
        assert u == 1 and v == b * (g - 2) and total == expected
        assert gross_a == 3 and gross_b == (10 if not b else 9 if g == 1 else 5)
        assert z == int(total == 0)
        assert first(books, links, cuts[4][k + 1][1] - 1, 4)[0] == r - 1
        result.append(total)
    return x, tuple(result)


def check():
    clocks = run_path(str(HERE / "three_clocks.py"))
    first = clocks["A"]["FIRST"]
    t = clocks["T"]
    panel = {}
    count = 0
    for row in t["records"]():
        x, result = read(row, False, first)
        key = tuple(row[:5]) + (x,)
        panel.setdefault(key, {})[tuple(map(int, row[5]))] = result
        count += 3
    for key, choices in panel.items():
        transfer(choices, key[-1])
    assert len(panel) == 48
    for row in clocks["records"]():
        read(row, False, first)
        count += 3
    control = [Counter(), Counter()]
    for row in run_path(str(HERE / "check_uneven.py"))["records"](t):
        x, result = read(row, True, first)
        if row[4]:
            count += 1
            for c, ans in zip(control, result[1:], strict=True):
                c[ans] += 1
        else:
            count += 3
    assert count == 1856
    assert control == [
        Counter({(True, True): 64, (True, False): 64}),
        Counter({(True, False): 64, (False, False): 64}),
    ]
    print(
        count,
        "aligned readings.",
        len(panel),
        "complete panels. Staggered controls",
        control,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
