"""Predict parity-resolved turn counts from a separate flat purchase on the same guide."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

R, N = 6, 4096
J = tuple(range(-15, 16))


def modes(reader):
    costs = []
    filters = []
    for number in (1, 2):
        a, b = Q(9, 10), Q(1)
        assert reader["count_below"](a, R) < number <= reader["count_below"](b, R)
        for _ in range(42):
            mid = (a + b) / 2
            if reader["count_below"](mid, R) >= number:
                b = mid
            else:
                a = mid
        costs.append((a, b))
        rate = (a + b) / 2
        v = {-16: Q(0), -15: Q(1)}
        for j in range(-15, 0):
            diagonal = 3 - Q(int(j == -R), 3)
            v[j + 1] = (diagonal - rate) * v[j] - v[j - 1]
        parity = 1 if number == 1 else -1
        if parity == -1:
            v[0] = Q(0)
        for j in range(1, 16):
            v[j] = parity * v[-j]
        filters.append([Q(round(10**6 * v[j] / v[R]), 10**6) for j in J])
    ratio = (1 - costs[0][1]) / (1 - costs[1][0]), (1 - costs[0][0]) / (1 - costs[1][1])
    assert Q(244926, 100000) < ratio[0] <= ratio[1] < Q(244927, 100000)
    return filters, ratio


def actual(d, reader, name, active):
    counts = Counter()
    case = d["cases"][name]
    hands = d["hands"].copy()
    records = {}
    issues = (u for u, n in enumerate(case["grants"]) for _ in range(n))
    for source, index in zip(issues, case["flights"], strict=True):
        if index not in records:
            records[index] = reader["read_flight"](d["books"][index], d["chart"])
        src, caught, visits = records[index]
        assert src == source and caught not in active
        for u, (door, quantity) in visits.items():
            assert u in active and door == hands[u]
            counts[u] += quantity
            hands[u] = (door + quantity) % 3
    _, caught, _ = records[case["flights"][0]]
    buyer, credit, door, payee, entry, priority = case["price"]
    assert buyer == d["sites"][caught] and credit == 1 and door == d["hands"][caught]
    assert 3 <= entry < 6 and priority[entry - 3] == buyer
    v = d["chart"][caught][0][door]
    if v is not None:
        assert payee == d["sites"][v]
    return counts, buyer


def working(d, pockets=True):
    tips = [15 - R, 15 + R]
    sides = {u: d["sides"][u][0] for u in tips} if pockets else {}
    active = set(range(31)) | set(sides.values())
    for u, s in sides.items():
        assert set(d["chart"][s][0]).intersection(active) == {u}
    for u in range(31):
        peers = {x for x in (u - 1, u + 1) if 0 <= x < 31}
        if u in sides:
            peers.add(sides[u])
        assert set(d["chart"][u][0]).intersection(active) == peers
    return sides, active


def flat_calibration(d, reader):
    sides, active = working(d)
    counts, _ = actual(d, reader, "6/flat", active)
    turns = Q(counts[15], 3)
    paid = d["cases"]["6/flat"]["grants"]
    assert all(counts[u] == 3 * turns for u in range(31))
    for u, s in sides.items():
        assert counts[s] == turns and counts[s] % 3 == 0
    for u in range(31):
        returned = Q(counts[sides[u]], 3) if u in sides else 0
        assert paid[u] == turns * (1 + (u in (0, 30))) - returned
    return turns


def band(d, reader, coeffs, source, pockets=True):
    h = reader["solve"](coeffs, R if pockets else 0)
    sides, active = working(d, pockets)
    weights = dict(enumerate(h))
    for u, pocket in sides.items():
        weights[pocket] = h[u] / 3
    lo = hi = N * (h[source] - coeffs[source])
    for u in sorted(active):
        start = d["hands"][u]
        peers = d["chart"][u][0]
        ordered = [weights.get(peers[(start + i) % 3], Q(0)) for i in range(3)]
        mean = sum(ordered) / 3
        shifts = [0, ordered[0] - mean, ordered[0] + ordered[1] - 2 * mean]
        lo += min(shifts)
        hi += max(shifts)
    return lo, hi


def check(guide):
    reader = run_path(str(guide / "read.py"))
    filters, ideal = modes(reader)
    print("closed-turn loss deficit ratio", *(float(x) for x in ideal))
    for level in (3, 202):
        d = json.loads(gzip.decompress((guide / f"level{level}.json.gz").read_bytes()))
        flat = flat_calibration(d, reader)
        for source in (-R, R):
            j = source + 15
            odd = [v if source > 0 else -v for v in filters[1]]
            even = filters[0]
            assert odd[j] == even[j] == 1
            assert band(d, reader, odd, j)[0] > 0
            for limit in (Q(23, 10), Q(3)):
                result = band(d, reader, [a - limit * b for a, b in zip(even, odd)], j)
                if limit == 3:
                    assert result[1] < 0
                else:
                    assert result[0] > 0
            # Open the held 4096 pulse histories only after computing the bound.
            case = "6/pulse" + format(source, "+d")
            paid = d["cases"][case]["grants"]
            assert paid == [N * int(i == j) for i in range(31)]
            for pockets in (True, False):
                if pockets:
                    panel = d
                    trial = case
                else:
                    extra = json.loads(
                        gzip.decompress(
                            (
                                Path(__file__).parent / f"control{level}.json.gz"
                            ).read_bytes()
                        )
                    )
                    panel = dict(d, **extra)
                    trial = case.replace("6/", "0/")
                assert panel["cases"][trial]["grants"] == paid
                _, active = working(d, pockets)
                before = [band(d, reader, w, j, pockets) for w in (even, odd)]
                if not pockets:
                    assert all(hi < 0 for lo, hi in before)
                counts, buyer = actual(panel, reader, trial, active)
                deltas = [
                    sum(t * Q(counts[i], 3) for i, t in enumerate(w)) - N
                    for w in (even, odd)
                ]
                assert all(
                    lo <= obs <= hi
                    for obs, (lo, hi) in zip(deltas, before, strict=True)
                )
                fraction = deltas[0] / deltas[1]
                if pockets:
                    assert Q(23, 10) < fraction < Q(3)
                print(
                    level,
                    source,
                    "pockets",
                    pockets,
                    "flat",
                    str(flat),
                    "work excesses",
                    *(round(float(x), 6) for x in deltas),
                    "ratio",
                    round(float(fraction), 6),
                    "priced catcher",
                    buyer,
                )


if __name__ == "__main__":
    check(
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
    )
