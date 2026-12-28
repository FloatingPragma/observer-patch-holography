"""Score the paired local records and verify the angle-free pressure formula."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
W, T = 2035, 160


def payments(books, doors):
    sent, received = Counter(), Counter()
    for site, entries in books.items():
        u = int(site)
        for word in bytes.fromhex(entries):
            assert word < 6
            if word < 3:
                sent[u, doors[u][word]] += 1
            else:
                received[sorted(doors[u])[word - 3], u] += 1
    assert sent == received
    return sent


def trail(books, doors, source):
    """Consume both endpoints' words in recorded order with one active signal."""
    pending = {int(k): deque(bytes.fromhex(v)) for k, v in books.items()}
    path = [source]
    while path[-1] != T:
        u = path[-1]
        side = pending[u].popleft()
        assert side < 3
        v = doors[u][side]
        assert pending[v].popleft() == 3 + sorted(doors[v]).index(u)
        path.append(v)
    assert not any(pending.values()) and path[-2:] == [417, T]
    return path


def wall(stages, doors, hand, extra=False):
    assert len(stages) == 4
    for n, entry in enumerate(stages):
        count = payments(entry, doors)
        if n == 0 and not extra:
            assert not count
        else:
            index = (hand + n - 1 + int(extra)) % 3
            assert count == {(W, doors[W][index]): 1}


def measure():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        raw = json.load(f)
    doors = {int(k): v for k, v in raw["rosters"].items()}
    assert doors[W] == [2044, 2038, 1940]
    cases = raw["cases"]
    assert len(cases) == 12
    skew, balanced_weights, lengths = [], [], {}
    for i in range(3):
        a, b, c = [doors[W][(i + j) % 3] for j in range(3)]
        idx = doors[a].index(W)
        x, y = [doors[a][(idx + j) % 3] for j in (1, 2)]
        for balanced in (0, 1):
            first = (i + balanced) % 3
            pair = [cases[f"{i}/{balanced}/{signal}"] for signal in (0, 1)]
            blank, flight = pair
            assert blank["science"] == {} and blank["wall"].keys() == {"0"}
            path = trail(flight["science"], doors, a)
            prefix = (
                [a, W, b, W, c, W, a, x]
                if balanced
                else [a, W, a, x, a, y, a, W, b, W, c]
            )
            assert path[: len(prefix)] == prefix and path.count(W) == 3
            assert path.count(T) == path.count(417) == 1
            lengths[i, balanced] = len(path) - 1
            counts = payments(flight["science"], doors)
            assert counts == Counter(zip(path, path[1:]))
            assert [counts[W, u] for u in doors[W]] == [1, 1, 1]
            sums = [counts[W, u] + counts[u, W] for u in doors[W]]
            (balanced_weights if balanced else skew).append(sums)
            assert flight["wall"].keys() == {"0", "1", "2", "3"}
            assert (
                flight["after"]
                == flight["wall"]["3"]
                == blank["after"]
                == blank["wall"]["0"]
            )
            assert flight["loaded"] == blank["loaded"]
            for signal, row in enumerate(pair):
                for n, stages in row["wall"].items():
                    wall(stages, doors, first + int(n))
                wall(row["after"], doors, first)
                wall(row["loaded"], doors, first, extra=True)
                assert row["prices"].keys() == {"0", "1", "2"}
                for dose, books in row["prices"].items():
                    count = payments(books, doors)
                    done = int(int(dose) + signal >= 2)
                    assert (
                        count[185, 162] == 1
                        and count[160, 167] == count[167, 162] == done
                    )
                    assert books["162"] == ("0304" if done else "04")
    return skew, balanced_weights, lengths


def pressure(skew, balanced):
    assert balanced == [[2, 2, 2]] * 3
    assert skew == [[3, 2, 1], [1, 3, 2], [2, 1, 3]]
    # Coefficients of each physical inner product in sum |I|² – 11/4 |I*|².
    for i in range(3):
        for j in range(3):
            gram = sum(v[i] * v[j] for v in skew)
            assert gram == 11 + 3 * (i == j)
            assert gram - Fraction(11, 4) * balanced[0][i] * balanced[0][j] == 3 * (
                i == j
            )
    # A 120-degree triple has Gram diagonal 1 and off-diagonal -1/2. It
    # realizes the lower bound max |I|²/p² >= 3, so that constant is sharp.
    for v in skew + balanced[:1]:
        norm_squared = sum(
            v[i] * v[j] * (1 if i == j else Fraction(-1, 2))
            for i in range(3)
            for j in range(3)
        )
        assert norm_squared == (0 if v == balanced[0] else 3)


def unequal_emitters(skew, balanced):
    # Rational unit bearings and unequal physical momenta form an arithmetic
    # control, independent of the measured contact counts used above.
    bearings = [(1, 0), (0, 1), (Fraction(-3, 5), Fraction(4, 5))]
    assert all(x * x + y * y == 1 for x, y in bearings)

    def squared(row, momentum):
        return sum(
            (momentum * sum(n * u[k] for n, u in zip(row, bearings))) ** 2
            for k in (0, 1)
        )

    p = (1, 2, 5)
    a = [squared(row, k) for row, k in zip(skew, p)]
    b = [squared(row, k) for row, k in zip(balanced, p)]
    assert min(b) > 0
    factor = (sum(x / y for x, y in zip(a, b)) - Fraction(11, 4)) / 9
    assert [y * factor for y in b] == [k * k for k in p]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    skew, balanced, lengths = measure()
    pressure(skew, balanced)
    unequal_emitters(skew, balanced)
    print(
        "Contacts through capture, by source arm (asymmetric, balanced):",
        [(lengths[i, 0], lengths[i, 1]) for i in range(3)],
    )
    print(
        "Six flights and six blanks. Capture task costs 1 versus 2; wall free work 0 throughout."
    )
    print("Measured incident + outgoing counts:", skew, balanced[0])
    print(
        "Conditional 9 p² = sum of three asymmetric squared impulses minus 11/4 of the balanced squared impulse."
    )
