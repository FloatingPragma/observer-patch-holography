"""The one-bit phase comparison at 40. Run python3 -IBS halfturns.py."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

ENV = run_path(str(Path(__file__).with_name("envelope.py")))
C, E, Q = ENV["C"], ENV["E"], ENV["Q"]


def greedy(lo, hi, span, cutoff=None):
    """Earliest necessary ends for a phase integer anywhere in [lo,hi]."""
    end = 0
    rows = []
    for i in range(31):
        c = end + 2 * (i % 2)
        width = max(
            3 + 2 * (i % 2), (4 * c - hi + 10) // 11, (lo + span - 4 * c + 14) // 15
        )
        width += 1 - width % 2
        rows.append((c, width))
        end = c + width
        if cutoff is not None and end >= cutoff:
            break
    return end, rows


def extrema(rows):
    return max(4 * c - 11 * w for c, w in rows), min(4 * c + 15 * w for c, w in rows)


def certificate(span, least, key):
    """Cover every possible integer K for an end earlier than least."""
    ranges = [(-11 * least, 15 * least)]
    leaves = 0
    while ranges:
        lo, hi = ranges.pop()
        if greedy(lo, hi, span, least)[0] >= least:
            leaves += 1
            continue
        assert lo < hi
        mid = (lo + hi) // 2
        ranges.extend(((lo, mid), (mid + 1, hi)))
    end, rows = greedy(key, key, span)
    left, right = extrema(rows)
    assert left <= key <= right - span and end == least
    assert right - left == span
    print(
        "Required phase width",
        span,
        "minimum half-turns",
        end,
        "certified intervals",
        leaves,
    )
    return rows


def dates(rows, bits):
    b = {1: 0}
    for start, stop, (c, width) in zip(C, E, rows, strict=True):
        b[start] = c
        for j in range(start + 1, stop):
            b[j] = b[j - 1] + 2
        b[stop] = c + width
    assert sorted(b) == list(range(1, 94))
    assert all(b[i] < b[i + 1] for i in range(1, 93))
    assert [b[i] % 2 for i in range(1, 94)] == bits
    return {i: F(v) for i, v in b.items()}


def release(minimum, slack, target):
    # Both R = D/J lower bounds exceed (22 sqrt(q) minimum / slack).
    gamma = F(3, 8)
    assert gamma**2 + F(1, 6) < (1 - gamma) ** 2 * (Q**2 - 1)
    log = ENV["P"]["FR"]["log_lower"](Q)
    assert (22 * minimum / slack * gamma * log) ** 2 * Q > target**2


def check():
    marks = ENV["P"]["histories"]()
    ENV["advances"](marks)
    bits = [int(m % 6 == 2) for m in marks[1]]
    assert [i for i in range(2, 94) if bits[i - 1] != bits[i - 2]] == E
    for i, j in zip(C, E, strict=True):
        assert i < j - 1 and bits[i - 1] == bits[j - 2] != bits[j - 1]
    assert Q == F(15, 11)
    assert 7 * Q**12 * 8 / (3 * F(22, 7)) > 245
    # A tighter upper bound on pi from Machin's formula and alternating sums.
    pi_upper = 16 * sum(F((-1) ** i, (2 * i + 1) * 5 ** (2 * i + 1)) for i in range(7))
    pi_upper -= 4 * (F(1, 239) - F(1, 3 * 239**3))
    assert 7 * Q**12 * 8 / (3 * pi_upper) > F(24564, 100)

    contact = dates(certificate(0, 2035, 3913), bits)
    assert not ENV["fit"](marks, contact, Q)
    for s, t, key in [(2, 2041, 3937), (4, 2107, 4821)]:
        b = dates(certificate(s, t, key), bits)
        assert ENV["fit"](marks, b, Q)
        # Positive floors in both trials. For equal floors x each way,
        # the phase penalty is 52x.
        assert ENV["fit"](marks, b, Q, (F(s, 53),) * 4)
        assert not ENV["fit"](marks, b, Q, (F(s, 52),) * 4)
    # At equal rates, take one half-turn on a change, two otherwise.
    equal = {1: F(0)}
    for j in range(2, 94):
        equal[j] = equal[j - 1] + 2 - int(bits[j - 1] != bits[j - 2])
    assert equal[93] == 153 and ENV["fit"](marks, equal, F(1))
    assert not ENV["fit"](marks, equal, Q)

    epsilon = F(1, 10002)
    assert epsilon / (1 - 2 * epsilon) == F(1, 100) ** 2
    release(F(2041), F(2), F(304926, 100))
    release(F(203498, 100), F(252, 100), F(241291, 100))
    print(
        "Equal rates fit at 153. Conditional release products exceed 3049.26 and 2412.91."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
