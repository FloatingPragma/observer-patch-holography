"""Range on the original and reference arms from independent local work surveys."""

from fractions import Fraction as F
import gzip
from itertools import pairwise
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def ballots(records, roster, members, sink, closing=None):
    sent, intake, totals, hands = {}, {}, {}, {}
    for v, book in records.items():
        u = int(v)
        near, priority, opening, debit, credit = roster[u]
        hand = opening if closing is None else closing[u]
        counts = [0] * 3
        marks = [bytearray() for _ in range(6)]
        for word in bytes.fromhex(book):
            slot = word & 7
            assert slot < 6
            marks[slot].append(word >> 3)
            if slot < 3:
                assert slot == hand
                counts[slot] += 1
                hand = (hand + 1) % 3
        for slot, payee in enumerate(near):
            if payee != sink:
                sent[u, payee] = marks[slot]
        for slot, payer in enumerate(priority):
            if payer >= 0:
                intake[payer, u] = marks[3 + slot]
        totals[u] = sum(counts)
        hands[u] = hand
    for u in members:
        for v in roster[u][0]:
            if v != sink:
                assert sent[u, v] == intake[u, v] and sent[v, u] == intake[v, u]
    return totals, hands


def root_floor(x, precision=10**9):
    assert x >= 0
    return F(isqrt((x.numerator * precision**2) // x.denominator), precision)


def euclidean_pivots(sites, squared):
    origin, *others = sites
    gram = [
        [(squared(u, origin) + squared(v, origin) - squared(u, v)) / 2 for v in others]
        for u in others
    ]
    pivots = []
    while gram:
        p = gram[0][0]
        assert p > 0
        pivots.append(p)
        gram = [
            [gram[i][j] - gram[i][0] * gram[0][j] / p for j in range(1, len(gram))]
            for i in range(1, len(gram))
        ]
    return pivots


def measurement():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    timed = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    science, pilot = data["routes"]
    assert science == timed["path"][2:] and pilot == timed["arms"]["both"]["pilot"]
    assert len(science) == 19 and len(pilot) == 27
    assert science[0] == pilot[0] == 1582 and science[-1] == pilot[-1] == 3432
    timing = run_path(str(HERE.parent / "read.py"))
    timing["main"]()
    roster = {int(u): v for u, v in data["roster"].items()}
    members = set(science) | set(pilot)
    assert len(members) == 44 and set(map(int, data["rows"])) == members
    # Compare addresses and opening dates on the very same timed exposure.
    for u in members:
        old = timed["arms"]["both"]["books"][str(u)]
        assert roster[u][:2] == [old["doors"], old["priority"]]
        assert roster[u][3:] == [old["issue"], old["credit"]]
        assert data["addresses"][str(u)] == old["address"]
    N = data["dose"]
    assert N == 512 and data["blank"]["collected"] == 1
    blank, closing = ballots(data["blank"]["books"], roster, members, data["sink"])
    columns = {}
    held = set()
    for key, row in data["rows"].items():
        u = int(key)
        assert row["collected"] == N + 1
        counts, _ = ballots(row["books"], roster, members, data["sink"])
        differences = {v: counts[v] - blank[v] for v in counts}
        assert min(differences.values()) >= 0
        if "after" in row:
            after, _ = ballots(row["after"], roster, members, data["sink"], closing)
            assert after == differences
            held.add(u)
        columns[u] = differences
    assert held == {science[0], science[9], pilot[13], science[-1]}

    def squared(u, v):
        return F(columns[u][u] + columns[v][v] - columns[u][v] - columns[v][u], 3 * N)

    a, c, d = science[0], science[3], science[-1]
    home = F(columns[c][c] - columns[a][a], 3 * N)
    cross_in = F(columns[d][a] - columns[d][c], 3 * N)
    cross_out = F(columns[a][d] - columns[c][d], 3 * N)
    assert home + cross_in + cross_out == squared(c, d) - squared(a, d)
    print(
        "Home, inward cross and outward cross contributions:", home, cross_in, cross_out
    )
    return science, pilot, squared


def report(science, pilot, squared):
    lengths = []
    for route in (science, pilot):
        edges = [squared(u, v) for u, v in pairwise(route)]
        assert min(edges) > 0
        lo = sum(map(root_floor, edges))
        lengths.append((lo, lo + F(len(edges), 10**9)))
    chord = root_floor(squared(science[0], science[-1]))
    landmarks = [science[i] for i in (0, 4, 9, 14, 18)]
    pivots = euclidean_pivots(landmarks, squared)
    all_sites = sorted(set(science + pilot))
    complete = euclidean_pivots(all_sites, squared)
    assert len(complete) == len(all_sites) - 1 == 43
    early = [squared(u, science[-1]) for u in science[:4]]
    assert all(x < y for x, y in pairwise(early))
    print("Original first four squared ranges to 3432:", list(map(str, early)))
    print("All-route squared-range Gram rank:", len(complete))
    ratio = lengths[0][0] / lengths[1][1]
    print(
        "Resolved route lengths:",
        [float(x[0]) for x in lengths],
        "endpoint chord",
        float(chord),
    )
    print(
        "Original/pilot length ratio and strict lower speed-ratio bound:", float(ratio)
    )
    print("Five-landmark Gram pivots:", [float(p) for p in pivots])
    assert chord > 0 and len(pivots) == 4
    assert lengths[0][0] > chord + F(1, 10**9)
    return lengths, chord, ratio, pivots


def held():
    data = json.loads(gzip.decompress((HERE / "held.json.gz").read_bytes()))
    roster = {int(u): v for u, v in data["roster"].items()}
    members = {1582, 1979, 3432}
    assert (
        data["seed"] == 1487
        and data["dose"] == 679
        and set(map(int, data["rows"])) == members
    )
    cols = {}
    for key, row in data["rows"].items():
        assert row["collected"] == data["dose"]
        cols[int(key)], _ = ballots(row["books"], roster, members, data["sink"])

    def squared(u, v):
        return F(cols[u][u] + cols[v][v] - cols[u][v] - cols[v][u], 3 * data["dose"])

    difference = squared(1979, 3432) - squared(1582, 3432)
    assert difference > 0
    print(
        "Held start, third contact and change, squared range:",
        squared(1582, 3432),
        squared(1979, 3432),
        difference,
    )
    return data["dose"], difference


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report(*measurement())
    held()
