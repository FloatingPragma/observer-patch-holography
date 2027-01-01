"""Read N, W and Z on the original and extended optical commands."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import accumulate, product
import json
from pathlib import Path
from runpy import run_path

CLOCK = Path(__file__).resolve().parents[2]
PEER = run_path(str(CLOCK / "peer" / "read_probe.py"))
N, W, Z, T, Q = (PEER[k] for k in ("N", "W", "Z", "T", "Q"))
GRID = tuple(product(range(3), repeat=2))
WEIGHTS = ((1, 1, 4), (1, 1, 2), (3, 3, 2), (5, 5, 6))


def prefixes(word):
    # The first N receipt is commissioning. Use the first seven of the
    # following 14, before the five receipts of the new inquiry.
    cut = -1
    buf = bytearray()
    for sym in word:
        buf.append(sym)
        if sym >= 3:
            cut += 1
            if cut % 19 == 0:
                buf.clear()
            if cut % 19 == 7:
                yield bytes(buf)
    assert cut % 19 == 0


def doors_at_z(word, windows):
    # Locate by the matched local receipt ordinal only. Score the fifth
    # issue after that receipt using Z's own recorded entries.
    positions, doors = {}, []
    for sym in word:
        if sym >= 3:
            positions[2 + len(positions)] = len(doors)
        else:
            doors.append(sym)
    for i, (command, probe) in enumerate(windows):
        assert sum(t[1] == N for t in command) == 14
        assert sum(t[1] == N for t in probe) == 5
        assert sum(t[1] == W for t in probe) == 3
        tick = max(t[5] for t in probe if t[1] == Z)
        pos = positions[tick]
        if i + 1 == len(windows):
            assert pos + 1 == len(doors)
            break
        assert (doors[pos] + 1) % 3 == doors[pos + 4]
        yield doors[pos + 4]


def read():
    reader = PEER["READ"]
    archive = reader["read"]("probe.json.gz", PEER["DIGEST"])
    lookup = {}
    for name, lab, row, answers in T["tours"]("5/1"):
        base = [T["R"]["reading"](s) for s, _ in answers]
        record = archive[name][Q["PROBE"]]
        ledger, _, windows = PEER["E"]["expand"](lab, row, answers, Q["PROBE"])
        assert T["B"]["books"](ledger, row["offsets"]) == record["words"]
        reader["match"](record["front"], ledger)
        signs = list(prefixes(bytes.fromhex(record["words"][str(N)])))
        if name == "records":
            for s, report in zip(signs, base, strict=True):
                assert lookup.setdefault(s, report) == report
            assert len(lookup) == 124
        n = [lookup[s] for s in signs]
        assert n == base
        marks = tuple(accumulate(record["front"][str(W)]))[2:]
        w = [r for r, _ in Q["decisions"](marks)]
        z = list(doors_at_z(bytes.fromhex(record["words"][str(Z)]), windows))
        assert w == n and len(z) == len(n) - 1
        assert z == [PEER["A"]["z_door"](*s) for s in n[:-1]]
        if name == "records":
            assert any(s == (0, 0) and d == 1 for s, d in zip(n, z))
            continue
        assert name == "later" and len(z) == 2304
        commands = json.loads(decompress((CLOCK / "later.json.gz").read_bytes()))[
            "pairs"
        ]
        return base, w, z, commands
    raise AssertionError("Missing long run")


def panel(data, weights):
    n, w, z, commands = data
    donor = dict(zip("NWPZ", (0, *weights), strict=True))
    counts = [donor[d] * donor[e] for d, e in commands]
    # Start the first window at commissioning. The first and last
    # windows have zero weight, so Z requires no unobserved endpoint.
    pairs = [p * q for p, q in zip(counts, counts[1:])]
    assert len(pairs) == 2304 and pairs[0] == pairs[-1] == 0
    books = Counter()
    original = Counter()
    yes = [0, 0, 0]
    scores = [0, 0, 0]
    for i, mass in enumerate(pairs):
        if not mass:
            continue
        triple = tuple(w[i - 1 : i + 2])
        books[triple] += mass
        original[tuple(n[i - 1 : i + 2])] += mass
        for lag in range(3):
            scores[lag] += (
                mass
                * (3 * int(n[i - 1][1] == 0) - 1)
                * (3 * int(n[i - 1 + lag][1] == 0) - 1)
            )
            yes[lag] += mass * int(z[i - 1] == z[i - 1 + lag] == 1)
    unit = sum(weights) ** 4
    factor = F(scores[1], scores[0])
    assert scores == [18 * unit * factor**j for j in range(3)]
    assert yes[0] == 3 * unit
    compare(original, unit, factor)
    return factor, books, unit, yes


def compare(books, unit, r):
    def prob(x, y):
        if x[0] != y[0]:
            return 0
        return (1 + 2 * r) / 3 if x == y else (1 - r) / 3

    for x, y, z in product(GRID, repeat=3):
        assert books[x, y, z] == unit * prob(x, y) * prob(y, z)


def cosine(k, x):
    a, b = 1, x
    for _ in range(k):
        a, b = b, 2 * x * b - a
    return a


def main():
    data = read()
    panels = [panel(data, row) for row in WEIGHTS]
    assert [p[0] for p in panels] == [F(1, 4) ** k for k in range(1, 5)]
    c1, c2, c3 = [(3 * p[0] - 1) / 2 for p in panels[:3]]
    # Moments of X=cos(theta), found without the fourth survival count.
    u, v, w = c1, (1 + c2) / 2, (3 * c1 + c3) / 4
    assert c2 != 2 * c1**2 - 1
    a = (w - u * v) / (v - u * u)
    b = v - a * u
    assert (a, b) == (-F(5, 8), F(7, 32))
    fourth_min = a * w + b * v
    floor = (5 + 4 * (8 * fourth_min - 8 * v + 1)) / 9
    assert floor == F(83, 128)
    # Five evaluations prove the degree-four identity for any real x.
    coeff = (85, 61, 40, 16)
    for x in map(F, range(-2, 3)):
        predicted = sum(c * (5 + 4 * cosine(k, x)) / 9 for k, c in enumerate(coeff, 1))
        assert predicted - F(179, 2) == F(512, 9) * (x * x - a * x - b) ** 2
    observed = sum(c * F(p[3][1], p[3][0]) for p, c in zip(panels, coeff, strict=True))
    assert observed == F(169, 2)
    assert (F(179, 2) - observed) / sum(coeff) == F(5, 202)
    for k, p in enumerate(panels, 1):
        c = (2 * cosine(k, F(1, 4)) + cosine(k, -F(7, 8))) / 3
        survival = (5 + 4 * c) / 9
        if k <= 3:
            r = (3 * survival - 1) / 2
            _, books, unit, yes = p
            compare(books, unit, r)
            assert yes == [unit * (1 + 2 * r**lag) for lag in range(3)]
        else:
            assert survival == floor
            assert F(p[3][1], p[3][0]) == F(43, 128) < floor
        print(
            "k",
            k,
            "N factor",
            p[0],
            "Z buyer counts",
            p[3],
            "clock prediction",
            survival,
        )
    print(
        "Three W triple tables and Z at both lags agree. Fourth Z falls below the sharp bound."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
