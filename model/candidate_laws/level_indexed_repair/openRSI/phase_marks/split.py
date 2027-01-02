"""One preparation, two sets of questions and a sharp joint price at W."""

from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

SEVEN = run_path(str(Path(__file__).with_name("seven.py")))
SIX = SEVEN["SIX"]
DATES = range(13)
DELAYS = range(6)


def questions():
    """Read early and late bits without supplying the date to either question."""
    probes = {}
    free = None
    for folder, digest in SIX["ARCHIVES"].items():
        raw = decompress((SIX["RELEASE"] / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
        dictionary, rows = json.loads(raw)
        for priority, n, bid, date, amount, mark, prep, books in rows:
            if (priority, n, bid) != (False, 96, 3):
                continue
            setup = tuple(dictionary[j] for j in prep)
            word = bytes.fromhex(dictionary[books[35]])
            if not amount:
                assert not date and free is None
                free = setup, word
            elif amount == 3:
                assert mark == 2 * date - 1 and date not in probes
                probes[date] = setup, word
    initial, reference = free
    assert set(probes) == set(range(25, 43)) and len(reference) >= 84
    assert all((v >= 251) == (i % 2 == 0) for i, v in enumerate(reference[:84]))
    second, late = [], []
    for date in range(25, 43):
        setup, word = probes[date]
        cut = 2 * date - 1
        assert setup == initial and word[:cut] == reference[:cut] and word[cut] < 251
        bits = SEVEN["company"](word[cut:], 58 if date <= 37 else 2)
        second.append(bits[1])
        if date <= 37:
            late.append(bits[52:58])
    assert second == [0, 0, 1, 0, 0, 0] * 3
    early = [tuple(second[j + d] for d in DELAYS) for j in DATES]
    for i, j in combinations(DATES, 2):
        if (j - i) % 6 == 0:
            assert early[i] == early[j] and late[i] != late[j]
        else:
            assert early[i] != early[j]
    print("Late reports 53 to 58 at W", *("".join(map(str, row)) for row in late))
    return early, late


def overlap(levels, steps, size):
    """Sum powers of an Nth root modulo Phi_N, N = 12, 18 or 36."""
    # Phi_N(x) = x^(2a) - x^a + 1 with a=N/6 for these three cases.
    assert size in (12, 18, 36)
    a = size // 6
    coefficients = [0] * size
    for k in levels:
        coefficients[k * steps % size] += 1
    for i in range(size - 1, 2 * a - 1, -1):
        coefficients[i - a] += coefficients[i]
        coefficients[i - 2 * a] -= coefficients[i]
    return tuple(coefficients[: 2 * a])


def product_clock(early, late, turns):
    """T contains six steps. A second clock distinguishes two or three turns."""
    size = 6 * turns
    fast, extra = range(0, size, turns), range(turns)
    full = [k + offset for k, offset in product(fast, extra)]
    assert full == list(range(size))
    unit = (1,) + (0,) * (size // 3 - 1)
    for j in range(size):
        for k in range(size):
            expected = tuple(size * (j == k) * z for z in unit)
            assert overlap(full, j - k, size) == expected
        if j < len(early):
            for d in DELAYS:
                expected = tuple(6 * early[j][d] * z for z in unit)
                assert overlap(fast, j - (2 - d), size) == expected
    # Project each late question onto its yes rays.
    for column in zip(*late, strict=True):
        yes = [k for k, bit in enumerate(column) if bit]
        for j in range(len(column)):
            assert (
                sum(overlap(full, j - k, size)[0] ** 2 for k in yes)
                == size**2 * column[j]
            )
    means = [Fraction(2 * sum(v), turns * len(v)) for v in (fast, extra, full)]
    assert means == [5, Fraction(turns - 1, turns), 6 - Fraction(1, turns)]
    print(len(early), "dates, costs in units of pi*hbar/T", *means)


def sine_bounds(n):
    """Bound sin(n*pi/36) by reflection and alternating series on [0,pi/2]."""
    n = abs(n) % 36
    n = min(n, 36 - n)
    assert 0 < n < 18
    lo, hi = Fraction(333, 106) * n / 36, Fraction(355, 113) * n / 36
    assert hi < Fraction(333, 212)

    def partial(x, count):
        total, term = 0, x
        for j in range(1, count + 1):
            total += term
            term *= -x * x / (2 * j * (2 * j + 1))
        return total

    return partial(lo, 6), partial(hi, 7)


def withheld(late):
    """Conditional bounds at t=11T/12 and a faster rival at the same dates."""
    signs = (-1, 1, -1, 1, -1, 1)
    for j, row in enumerate(late):
        assert sum(s * b for s, b in zip(signs, row, strict=True)) == (j == 6) - (
            j == 12
        )
        assert row[-1] == int(j in (6, 7))
    assert set(range(1, 13)) | {18 - d for d in range(1, 13)} == set(range(1, 18))
    lo, hi = [], []
    for j in range(18):
        a, b = sine_bounds(11 - 2 * j)
        lo.append(1 / (324 * b**2))
        hi.append(1 / (324 * a**2))
    assert sum(lo) < 1 < sum(hi)
    missing = sum(hi[13:])
    assert lo[6] - hi[12] - 3 * missing > Fraction(352, 1000)
    assert hi[6] - lo[12] + 3 * missing < Fraction(453, 1000)
    assert lo[6] + lo[7] > Fraction(452, 1000)
    assert hi[6] + hi[7] + missing < Fraction(470, 1000)
    # A 36-level second factor separates all marked rays and the half step.
    for j in range(1, 36):
        assert not any(overlap(range(36), j, 36))
    assert 11 not in [2 * j for j in DATES]
    print("At both minima and m = 2: 0.452 < P58 < 0.470, 0.352 < signed sum < 0.453")


if __name__ == "__main__":
    early, late = questions()
    product_clock(early[:12], late[:12], 2)
    product_clock(early, late, 3)
    withheld(late)
