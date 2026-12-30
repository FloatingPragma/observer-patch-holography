"""Reconstruct each paid door survey, pair the tickets and enumerate receiving groups."""

import gzip
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
CREW = (
    32670725,
    32670726,
    32674307,
    32674310,
    32674328,
    32674330,
    32674335,
    32676864,
    32676866,
    32676868,
    32676871,
    32676893,
    32676894,
)
A, B, C = 32676894, 32674330, 32676871
D, E = 32674305, 32670721
# Numerators in CREW order. The full-turn equations verify these certificates.
CERT = {
    D: (96, (3, 1, 21, 39, 8, 1, 3, 39, 8, 16, 21, 6, 2)),
    E: (504, (87, 197, 21, 7, 8, 1, 3, 203, 64, 48, 105, 18, 6)),
}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def survey(row, roster):
    hands = {}
    for grant, source, dest, issue, receipt in row:
        assert grant == 2 and source not in hands
        assert issue in range(3) and receipt in range(3, 6)
        assert (
            roster[source][0][issue] == dest and roster[dest][1][receipt - 3] == source
        )
        hands[source] = issue
    assert set(hands) == set(CREW)
    return hands


def interfaces(roster):
    exits = {v for u in CREW for v in roster[u][0]} - set(CREW)
    assert set(roster) == set(CREW) | exits and len(exits) == 12
    reaches = exits.copy()
    while enlarged := {
        u for u in CREW if u not in reaches and set(roster[u][0]) & reaches
    }:
        reaches.update(enlarged)
    assert set(CREW) <= reaches
    result = {}
    for outlet, (denominator, values) in CERT.items():
        h = {u: F(int(u == outlet)) for u in exits}
        h.update({u: F(n, denominator) for u, n in zip(CREW, values, strict=True)})
        assert all(3 * h[u] == sum(h[v] for v in roster[u][0]) for u in CREW)
        result[outlet] = h
    return exits, result


def clearance(raw, hands, stock, roster, exits):
    outgoing, incoming, counts = Counter(), Counter(), Counter()
    end = hands.copy()
    for key, word in raw.items():
        u = int(key)
        for op in bytes.fromhex(word):
            if op < 3:
                assert u in end and op == end[u] and stock[u] > 1
                outgoing[u, roster[u][0][op]] += 1
                stock[u] -= 1
                end[u] = (end[u] + 1) % 3
            else:
                assert op < 6
                v = roster[u][1][op - 3]
                incoming[v, u] += 1
                if u in end:
                    stock[u] += 1
                else:
                    assert u in exits
                    counts[u] += 1
    assert outgoing == incoming and all(stock[u] == 1 for u in CREW)
    return end, counts


def correction(h, roster, start, end):
    def potential(u, hand):
        return sum(h[u] - h[v] for v in roster[u][0][:hand])

    return sum(potential(u, end[u]) - potential(u, start[u]) for u in CREW)


def check(row, old):
    roster = {int(u): faces for u, faces in row["roster"].items()}
    exits, values = interfaces(roster)
    initial = survey(row["singles"]["flight/"]["initial"], roster)
    for key, item in row["singles"].items():
        mode, arm = key.split("/")
        past = old["tests"][mode][arm]
        assert item["inbound"] == past["capture"]
        prior = {u: past["first"].get(str(u), (0, 0))[0] for u in CREW}
        for u in CREW:
            for tag in bytes.fromhex(item["inbound"].get(str(u), "")):
                prior[u] += 1 if tag >= 3 else -1
        if mode == "flight":
            # The distant launch at either of these physical workers is funded.
            for letter, donor in (("A", 32670726), ("B", 32674318)):
                if letter in arm and donor in prior:
                    prior[donor] += 1
        else:
            for letter, site in (("A", A), ("B", B)):
                prior[site] += int(letter in arm)
        for u in row["fill"]:
            prior[u] += 1
        extras = Counter(A if c == "A" else B for c in arm)
        assert prior == {u: 1 + extras[u] for u in CREW}
        start = survey(item["initial"], roster)
        assert start == initial
        end, count = clearance(item["observations"], start, prior, roster, exits)
        assert end == survey(item["final"], roster)
        assert (count[D], count[E]) == (int(bool(arm)), 0)
        for outlet, h in values.items():
            corrected = count[outlet] + correction(h, roster, start, end)
            assert corrected == sum(h[u] * n for u, n in extras.items())
            b = F(1, 2) if outlet == D else F(1, 6)
            assert corrected / h[A] == int("A" in arm) + b * int("B" in arm)
        if mode == "local":
            original = row["singles"][f"flight/{arm}"]
            assert all(
                item[k] == original[k] for k in ("initial", "final", "observations")
            )
    warm, _ = clearance(row["warm"], initial, dict.fromkeys(CREW, 4), roster, exits)
    assert warm == survey(row["warm_survey"], roster)
    totals = []
    for letter, u in (("A", A), ("B", B)):
        item = row["period"][letter]
        stock = dict.fromkeys(CREW, 1)
        stock[u] += 4032
        end, count = clearance(item["observations"], warm, stock, roster, exits)
        assert end == warm == survey(item["final"], roster)
        assert sum(count.values()) == 4032
        assert all(count[v] == 4032 * h[u] for v, h in values.items())
        totals.append(count)
    return totals


def apertures(a, b):
    assert set(a) == set(b) and len(a) == 12 and min(a.values()) > 0
    ratios, equal = Counter(), []
    for size in range(1, 13):
        for group in combinations(sorted(a), size):
            ratio = F(sum(b[v] for v in group), sum(a[v] for v in group))
            ratios[ratio] += 1
            if ratio == 1:
                equal.append(set(group))
    assert sum(ratios.values()) == 4095 and equal == [set(a)]
    assert [ratios[F(x, y)] for x, y in ((1, 2), (1, 6), (1, 3), (2, 3))] == [
        9,
        47,
        0,
        2,
    ]
    return ratios


def measure():
    runs = load(HERE / "books.json.gz")
    old = load(HERE.parent / "reset.json.gz")
    assert set(runs) == {"0/0", "0/1", "1/0", "1/1"}
    first = None
    for key, row in runs.items():
        totals = check(row, old[int(key[0])])
        first = totals if first is None else first
        assert first == totals
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    a, b = measure()
    ratios = apertures(a, b)
    print("4032 purchases per input; outlet, A, B")
    for u in sorted(a):
        print(u, a[u], b[u])
    print("A-normalized B readings", F(b[D], a[D]), F(b[E], a[E]))
    print(
        "Half, two thirds, whole apertures",
        ratios[F(1, 2)],
        ratios[F(2, 3)],
        ratios[F(1)],
    )
