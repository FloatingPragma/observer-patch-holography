"""Which comparisons of receipt clocks follow from the direct payment books?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
N, W, P, Z = CREW = R["CREW"]
HALF = F(1, 2)


def direct(data, row):
    """Drop external edges. Include commissioning. Pair each directed edge in order."""
    books = {}
    incoming = defaultdict(list)
    outgoing = defaultdict(list)
    for u in CREW:
        chart = data["graph"][str(u)]
        book = books[u] = []
        received = 0
        for code in bytes.fromhex(row["words"][str(u)]):
            credit, slot = divmod(code, 3)
            v = chart[credit][slot]
            if v not in CREW:
                continue
            if credit:
                received += 1
                incoming[v, u].append(received)
            else:
                outgoing[u, v].append(received)
            book.append((credit, v))
    assert incoming.keys() == outgoing.keys()
    assert all(len(incoming[e]) == len(outgoing[e]) for e in incoming)
    return books, incoming, outgoing


def bounds(incoming, outgoing, u):
    """Bound each leaf receipt by N's credit on issue and first later reply."""
    sent = outgoing[N, u]
    assert incoming[N, u] == list(range(1, 1 + len(sent)))
    replies = list(zip(outgoing[u, N], incoming[u, N], strict=True))
    result = []
    for k, n in enumerate(sent, start=1):
        assert n == 3 * (k - 1) + CREW.index(u)
        after = next((j for r, j in replies if r >= k), None)
        result.append((n, after))
    return result


def feasible(books, incoming):
    """Check affine dates at both endpoints of the proposed flight interval."""

    def date(u, k):
        if u == N:
            return k
        return 3 * (k - 1) + CREW.index(u) + HALF

    for u, book in books.items():
        times = []
        count = Counter()
        for credit, v in book:
            edge = (v, u) if credit else (u, v)
            target = incoming[edge][count[edge]]
            count[edge] += 1
            t = date(edge[1], target)
            times.append((t, t if credit else t - HALF))
        for (x, y), (a, b) in pairwise(times):
            assert x <= a and y <= b and (x, y) != (a, b)


def retime(word, sparse):
    """A fitted control using N alone. Commissioning removed as in read.py."""
    cheap = {"PWZ", "WZW", "ZWP", "PWW", "PZZ", "ZZW"}
    dear = {"PW", "PZ", "WPW", "PWP", "WPZ", "ZPZ", "PZP"}
    t = 0
    marks = defaultdict(list)
    for i, letter in enumerate(word):
        key = word[max(0, i - 2) : i + 1]
        t += 1 + HALF * ((key in dear) - (key in cheap))
        marks[letter].append(t)
    for letter, delta in (("P", 3), (sparse, 9)):
        assert all(b - a == delta for a, b in pairwise(marks[letter]))


def check():
    R["check"]()
    data = json.loads((HERE / "records.json").read_bytes())
    spans = {}
    # Additional cyclic shifts of the grants, derived by the door recurrence.
    for drive in ("PWW", "ZPZ", "PZZ"):
        cycle = R["orbit"](drive)
        assert len(cycle) == 9
        retime(cycle * 3, "W" if "Z" in drive else "Z")
    for drive in R["CYCLES"]:
        for length in (12, 24):
            row = data[f"{drive}-{length}"]
            books, incoming, outgoing = direct(data, row)
            feasible(books, incoming)
            word = R["receipts"](row, data["graph"][str(N)][1])
            retime(word, "W" if drive == "ZZP" else "Z")
            for u, k in ((W, 3), (P, 3), (Z, 1)):
                windows = bounds(incoming, outgoing, u)
                offsets = tuple(j - n for n, j in windows if j is not None)
                cycle = offsets[:3]
                assert 1 <= min(cycle) <= max(cycle) <= 7 and 1 in cycle
                for i, (n, j) in enumerate(windows):
                    expected = n + cycle[i % 3]
                    assert j == (expected if expected <= len(word) + 1 else None)
                if length == 24:
                    spans[drive, u] = cycle
                    lo, hi = windows[k - 1]
                    last, end = windows[k + 8]
                    assert (hi - lo, last - hi, end - lo) == (1, 26, 28)
            # Include N's commissioning receipt even though the payer word drops it.
            pulses = incoming[P, N]
            assert pulses == [2 + j for j, letter in enumerate(word) if letter == "P"]
            if drive == "WPW":
                assert pulses[:4] == [2, 6, 9, 11]
                assert bounds(incoming, outgoing, P)[:4] == [
                    (2, 6),
                    (5, 6),
                    (8, 9),
                    (11, 15),
                ]
                assert word[4:10] == "PWWPWP"
                # On the next cycle the 4-gap and the 2-gap share the initial WPW.
                assert word[6:14] == "WPWPWZWP"
            else:
                assert pulses[:4] == [3, 6, 9, 12]
    return {drive: tuple(spans[drive, u] for u in (W, P, Z)) for drive in R["CYCLES"]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
