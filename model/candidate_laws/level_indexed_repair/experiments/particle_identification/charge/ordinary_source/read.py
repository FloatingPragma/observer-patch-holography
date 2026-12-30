"""Rejoin both ends of every working ticket and compare the surplus to every ternary meter."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE / "meter.py"))
door, drains = METER["door"], METER["drains"]
SINK = 2 * 20 * 4**5


def contacts(u):
    return [door(5, u, k)[0] for k in range(3)]


def vector(q, u):
    if u == SINK:
        return (0, 0)
    v = q[u // 2]
    return (0, v) if u % 2 else (v, 0)


def projections(coords, mode):
    return sum(x * y for x, y in zip(coords, mode, strict=True)) % 3


def closing_reader(books, q, mode):
    """Only the starting and ending doors enter the enrolled phase response."""
    total = 0
    for u, (first, _, _, raw) in books.items():
        turns = sum((code & 7) < 3 for code in bytes.fromhex(raw))
        steps = turns % 3
        own = projections(vector(q, u), mode)
        neighbours = [
            projections(vector(q, v), mode) if not drains(5, v) else 0
            for v in contacts(u)
        ]
        assert (3 * own - sum(neighbours)) % 3 == 0
        for j in range(steps):
            total += own - neighbours[(first + j) % 3]
    return total % 3


def flight(arm, q):
    books = {int(u): r for u, r in arm["books"].items()}
    words = {u: bytes.fromhex(r[3]) for u, r in books.items()}
    # The sole new job in flight leaves one more issue than intake at its
    # starting working site and balance zero everywhere else when absorbed.
    balance = {
        u: sum(1 if (code & 7) < 3 else -1 for code in w) for u, w in words.items()
    }
    (current,) = [u for u, n in balance.items() if n == 1]
    assert all(n == (u == current) for u, n in balance.items())
    route = [current]
    seen = Counter()
    issues, credits = Counter(), Counter()
    dates = []
    while current != SINK:
        code = words[current][seen[current]]
        side = code & 7
        assert side == (books[current][0] + issues[current]) % 3
        seen[current] += 1
        issues[current] += 1
        target = contacts(current)[side]
        d = books[current][1] + issues[current]
        if drains(5, target):
            dates.append((d, None))
            current = SINK
        else:
            priority = sorted(v for v in contacts(target) if not drains(5, v))
            got = words[target][seen[target]]
            assert (got & 7) == 3 + priority.index(current)
            assert (got >> 3) == (code >> 3)
            seen[target] += 1
            credits[target] += 1
            dates.append((d, books[target][2] + credits[target]))
            current = target
        route.append(current)
    assert all(n == len(words[u]) for u, n in seen.items())
    assert set(seen) == set(words) and len(dates) == arm["issues"]

    # Enumerate all meters, allowing either sign and both register lanes. A
    # projection carries the source sign as bare stock only if it agrees at
    # every working arrival. Do not use the absorbing endpoint in this test.
    vectors = [vector(q, u) for u in route]
    initial = vectors[0]
    first_zero = next((k for k, v in enumerate(vectors[1:-1], 1) if v == (0, 0)), None)
    eligible = [m for m in product(range(3), repeat=2) if projections(initial, m)]
    remaining = eligible.copy()
    first_failure = None
    for i, v in enumerate(vectors[1:-1], 1):
        remaining = [
            m for m in remaining if projections(v, m) == projections(initial, m)
        ]
        if eligible and not remaining:
            first_failure = i
            break
    # Independent terminal inference: weight the residual turns of all visited
    # sites against their own pre-grant ready door with no source supplied.
    terminal = tuple(closing_reader(books, q, mode) for mode in ((1, 0), (0, 1)))
    assert terminal == initial
    return route, dates, vectors, first_zero, first_failure


def main():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    q = METER["weights"]()
    donors = METER["donors"](q)
    assert archive["blank"] == 0 and set(archive["arms"]) == set(donors)
    print("Unfunded sphere issues before clearance:", archive["opening_issues"])
    assert archive["opening_issues"] == 83561081
    histories = {}
    expected = {
        "original": (357, 2, 2),
        "same": (323, 2, 2),
        "opposite": (347, 4, 2),
        "zero": (329, 1, None),
        "mirror": (265, 2, 2),
    }
    for name, u in donors.items():
        arm = archive["arms"][name]
        route, dates, vectors, zero, loss = flight(arm, q)
        assert route[0] == u
        assert (len(dates), zero, loss) == expected[name]
        histories[name] = list(zip(route[:-1], route[1:], dates, strict=True))
        print(
            name,
            u,
            "label",
            vectors[0],
            "issues",
            len(dates),
            "first zero",
            zero,
            "last mode fails",
            loss,
        )
        if loss:
            print(
                "  first tickets:",
                list(zip(route, route[1:], dates, vectors[1:]))[:loss],
            )
    assert histories["original"][:2] == [
        (0, 4097, (2659, 2641)),
        (4097, 8192, (2644, 2625)),
    ]
    even = ("original", "same", "opposite", "zero")
    tail = histories["same"]
    assert len(tail) == 323 and all(histories[n][-323:] == tail for n in even)
    recipients = {u for a, b, _ in tail[1:] for u in (a, b) if u != SINK}
    assert len(recipients) == 165 and tail[1][:2] == (101, 124)
    for u in recipients:
        assert len({tuple(archive["arms"][n]["books"][str(u)]) for n in even}) == 1
    assert tail[-1] == (2330, SINK, (681, None))
    assert contacts(2330)[1] == 2335 and drains(5, 2335)
    print(
        "323 identical final jobs in four arms. All 165 later working registers"
        " have identical complete new books."
    )


if __name__ == "__main__":
    assert __debug__
    main()
