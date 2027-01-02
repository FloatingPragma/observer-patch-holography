"""Squared circulation at two relays after their last top-ups."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "continuing.py"))

# Archives, digest of decompressed JSON and location of the local grant register.
PANELS = {
    "two_readings": (
        "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5",
        6,
    ),
    "three_probes": (
        "ec793243d16c64834f19534a16434c611ad754874425d0d611317b6e80b870a0",
        6,
    ),
    "three_clocks": (
        "6fa00571a336c5131bd9e06b7784cd396ab555a4e3786670044655e5656b2adf",
        6,
    ),
    "uneven": ("20e2b152ef0fb9f64a959fd2a64b6e541d6481a198e2b2f066669d0174c58460", 6),
    "quiet_work": (
        "c85c564a52e20699f4186de856513107508d0ce0f332f2fab4ac47e0c780357e",
        6,
    ),
    "paired_probe": (
        "4f4e5115569049049fc9128756eea002ad171873b8ef19b15d60faeefe3c5d68",
        5,
    ),
    "six": ("ae5a8a6415125494bc3eb8a6398e6c4caba7eaf8ef46e61899bb1b4673a7b0f1", 5),
    "last_issue": (
        "95fd88c8446e1a8b40e22c4f1898f4782b3cb544d804288fa5984ef204878f33",
        5,
    ),
    "follow_up": (
        "bb078ea88890e34ee2590ebe6e725ef8950ed7d611c4a87ad9322d391f976e71",
        5,
    ),
}


def records(name, match=False):
    h, j = PANELS[name]
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == h
    for row in json.loads(raw):
        p, s, a, c = row[:4]
        if match and (a or c or row[4] != (118 if name == "paired_probe" else 114)):
            continue
        if name in ("six", "last_issue", "follow_up") and (a or c):
            # Retain the common direct opening with one unit at each worker.
            continue
        yield p, s, row[j], tuple(map(bytes.fromhex, row[j + 1]))


def cost(book):
    # After the 174th through 198th complete issue triples.
    ends = [j + 1 for j, door in enumerate(book) if door == 2]
    assert [d for d in book if d < 3] == [0, 1, 2] * 200
    assert len(ends) == 200
    budget = [600 + j - 6 * i for i, j in enumerate(ends, 1)][173:198]
    drops = [a - b for a, b in zip(budget, budget[4:])]
    assert drops == [10] * 21
    return tuple(a - b for a, b in zip(budget, budget[2:]))


def compare(x, y, d):
    # Twelve origins. The last stored lag is eight.
    def moment(u, v, k):
        return sum(u[j] * v[j + k] for j in range(4, 16))

    assert sum(x[4:16]) == sum(y[4:16]) == 0
    assert [moment(x, x, k) for k in range(9)] == [12, 0, -12, 0, 12, 0, -12, 0, 12]
    if d:
        assert y == x
        return
    assert [moment(y, y, k) for k in range(9)] == [
        12,
        -12,
        12,
        -12,
        12,
        -12,
        12,
        -12,
        12,
    ]
    assert all(moment(x, y, k) == moment(y, x, k) == 0 for k in range(9))
    assert all(x[i] * y[i] * x[i + 1] == 1 for i in range(23))
    assert sum(x[i] * x[i + 1] for i in range(12, 20) if y[i] == -1) == -4

    # One period fixes all words here. Reversal about the first x sends
    # the y measured half a turn later to the y half a turn earlier.
    def words(step=1, delta=0):
        return Counter(
            tuple(
                (x[(i + step * j) % 4], y[(i + step * j + delta) % 4]) for j in range(4)
            )
            for i in range(4)
        )

    assert words() == words(-1, -1) and words() != words(-1)


def read(p, s, log, books):
    # Keep all sponsor ordinals absolute.
    cuts = C["capture"](p, 0, books)
    m, n = [sum(h == u for h, _, _ in log) - 1 for u in (8, 23)]
    d = m - n
    assert (m, n) in ((0, 0), (1, 1), (3, 3), (1, 0))
    for h, pos, amount in log:
        j = C["U"].index(h)
        assert pos < cuts[1][174][2][j] and pos < cuts[4][174][2][j]
    g = C["S"]["sample"](books[5], 10, 54 + 3 * s, check_rates=True)
    # Keep the two cuts separate, though their signed pasts can overlap.
    u, v = C["window"](cuts, 174, 24)
    assert u == tuple(
        ((-2, 2, 0, 0)[(k + m) % 4] if g == 1 else 0) for k in range(174, 198)
    )
    if d:
        assert v == tuple(-j // 2 for j in u)
    else:
        assert v == tuple((-1, 0, 1, 0)[(k + n) % 4] for k in range(174, 198))
    cost(books[0])
    costs = cost(books[7])
    ends = [j + 1 for j, door in enumerate(books[7]) if door == 2]
    marks = [ends[k] - ends[k - 1] - 3 for k in range(174, 198)]
    assert marks == [1 - q * q for q in v]
    if not d:
        assert set(costs) == {5}
    if g == 3:
        assert sum(v[i] != 0 for i in range(12, 24)) == 6
        return g, d, costs
    assert g == 1
    x = tuple(j * j // 2 - 1 for j in u)
    y = tuple(2 * j * j - 1 for j in v)
    compare(x, y, d)
    links = C["G"]["P"]["G"]["ROUTES"](p, books)
    for i in range(12, 24):
        # Forecast the 12 final increments at 23 solely from earlier 8 increments.
        j = i - 8
        assert cuts[4][174 + i][2][1] >= cuts[1][174 + j + 1][1]
        k = 174 + i
        # The older cut at 8 precedes an issue at 23 received by 40
        # even before the triple that begins this return measurement.
        assert cuts[4][k - 3][2][1] >= cuts[1][k - 7][1]
        assert any(
            pos < ends[k - 1] - 3 and sender == 4 and sent >= cuts[4][k - 3][1]
            for pos, sender, sent in links[7]
        )
        expected = x[j] if d else -x[j - 1] * x[j]
        assert marks[i] == (1 - expected) // 2
        if d:
            assert -u[j] == 2 * v[i] and x[j] == y[i]
        else:
            assert u[j - 1] + u[j] == 2 * v[i]
            assert x[j - 1] * x[j] == -y[i]
    return g, d, costs


def matched():
    one = {}
    for name in ("six", "last_issue", "follow_up"):
        for p, s, log, books in records(name, match=True):
            one[p, s] = log, books
    count = 0
    for p, s, log, books in records("paired_probe", match=True):
        old, orig = one[p, s]
        assert old == log[:-1] and log[-1][0] == 23
        last = log[-1][1]
        assert orig[:3] == books[:3] and orig[4][:last] == books[4][:last]
        assert books[3].startswith(orig[3]) and len(books[3]) == len(orig[3]) + 2
        assert orig[7] != books[7]
        count += 1
    assert count == 10
    print("Pairs", count, flush=True)


def check():
    matched()
    totals, prices = Counter(), Counter()
    for name in PANELS:
        found = Counter()
        for row in records(name):
            g, d, costs = read(*row)
            found[g, d] += 1
            prices.update((d, q) for q in costs)
        totals.update(found)
        print(name, dict(found), flush=True)
    assert totals == Counter({(1, 0): 682, (3, 0): 672, (1, 1): 124})
    print(
        "Settings",
        sum(totals.values()),
        "held readings",
        12 * (totals[1, 0] + totals[1, 1]),
        "two-turn costs",
        dict(prices),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
