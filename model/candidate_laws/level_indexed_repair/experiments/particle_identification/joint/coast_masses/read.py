"""Score the fixed-link echoes, the actual two-input meeting, and the mass test."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
W, S = 2035, 2044


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def decode(books, doors):
    """Verify every bilateral ticket, including its directed ordinal and mark."""
    sent, received, journals = {}, {}, {}
    for key, raw in books.items():
        station = int(key)
        counts = Counter()
        credit = 0
        row = []
        for word in bytes.fromhex(raw):
            op = word % 8
            assert op < 6
            incoming = op >= 3
            if incoming:
                peer = sorted(doors[key])[op - 3]
                credit += 1
                edge, table = (peer, station), received
            else:
                peer = doors[key][op]
                edge, table = (station, peer), sent
            counts[edge] += 1
            ticket = (*edge, counts[edge])
            assert ticket not in table
            table[ticket] = word // 8
            row.append((incoming, peer, credit))
        journals[station] = row
    assert sent == received
    return journals


def prompt_echoes(journals):
    """Match W's issue and return on the part of S's book funded solely by W."""
    launches = [t for inc, peer, t in journals[W] if not inc and peer == S]
    returns = [t for inc, peer, t in journals[W] if inc and peer == S]
    pairs = []
    for n, (inc, peer, credit) in enumerate(journals[S]):
        if inc and peer != W:
            break
        if not inc and peer == W:
            # S starts with exactly one resident. Every earlier issue spends
            # one receipt. This prompt reply has one unspent incoming payment.
            assert n == 2 * credit - 1
            assert journals[S][n - 1] == (True, W, credit)
            pairs.append((launches[credit - 1], returns[len(pairs)]))
    return pairs


def squared_stretch(pairs, i, j):
    send, reply = pairs[i]
    next_send, next_reply = pairs[j]
    assert next_send > send and next_reply > reply
    return F(next_reply - reply, next_send - send)


def clock_control():
    archive = load(HERE.parent / "frequency/books.json.gz")
    settings = {
        "11/2": [(1, 3), (6, 8), (11, 14), (16, 19)],
        "10/2": [(0, 1), (2, 4), (5, 8), (9, 11)],
        "11/0": [(3, 6), (8, 11), (14, 16)],
    }
    for setting, expected in settings.items():
        for hand in range(3):
            row = archive["cases"][f"divider/{setting}/{hand}"]
            assert prompt_echoes(decode(row, archive["doors"])) == expected
    a2 = squared_stretch(settings["11/2"], 1, 2)
    b2 = squared_stretch(settings["10/2"], 2, 3)
    c2 = squared_stretch(settings["11/0"], 1, 2)
    d2 = squared_stretch(settings["10/2"], 1, 2)
    assert (a2, b2, c2, d2) == (F(6, 5), F(3, 4), F(5, 6), F(4, 3))
    assert a2 * c2 == b2 * d2 == 1
    # Here c=1/a and d=1/b. The apparent mass ratio is (d-b)/(a-c).
    fake_ratio_squared = ((d2 - 1) ** 2 / d2) / ((a2 - 1) ** 2 / a2)
    assert fake_ratio_squared == F(5, 2)
    return archive["doors"]


def meeting_control(doors):
    archive = load(HERE.parents[1] / "matter/exchange/saturation-books.json.gz")
    # Independent of the echo preparation, the two archives share this roster.
    neighbours = doors[str(W)]
    assert neighbours == [2044, 2038, 1940]
    for marks, hand in product(("11", "12", "21", "22"), range(3)):
        row = archive[f"{marks}/{hand}/pair/0"]["first"]
        journals = decode(row, doors)
        expected = [neighbours[(hand + n) % 3] for n in (0, 1)]
        assert journals[W] == [
            (True, 1940, 1),
            (True, 2038, 2),
            (False, expected[0], 2),
            (False, expected[1], 2),
        ]
        for peer in expected:
            assert any(inc and u == W for inc, u, _ in journals[peer])


def balances(a, b, c, d, ratio):
    return ratio * a + b == ratio * c + d and ratio / a + 1 / b == ratio / c + 1 / d


def examples():
    # A held fourth coast and a definite mass ratio on ideal calibrated inputs.
    a, b, c = F(2), F(1), F(3, 2)
    d = a * c / b
    ratio = (d - b) / (a - c)
    assert d == 3 and ratio == 4 and balances(a, b, c, d, ratio)
    assert not balances(a, b, c, F(29, 10), ratio)
    # Unseen guide reaction in units of a hypothetical common rest mass.
    assert (c + d - a - b, 1 / c + 1 / d - 1 / a - 1 / b) == (F(3, 2), -F(1, 2))
    # Simultaneous +/- 1/100 errors in each directly calibrated stretch.
    delta = F(1, 100)
    lo = (d - b - 2 * delta) / (a - c + 2 * delta)
    hi = (d - b + 2 * delta) / (a - c - 2 * delta)
    assert (lo, hi) == (F(99, 26), F(101, 24))
    # A straight-through assignment leaves every positive mass ratio possible.
    assert all(balances(a, b, a, b, F(k, 3)) for k in range(1, 19))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    meeting_control(clock_control())
    examples()
    print("Three echo preparations at 2035, each at three caller hands, verified.")
    print(
        "Fixed-link echo windows pass the elastic check with apparent squared mass ratio 5/2."
    )
    print("Twelve separate two-in/two-out meetings verified at 2035.")
    print(
        "Ideal example: mass ratio 4, bounded by [99/26, 101/24] at the stated errors."
    )
