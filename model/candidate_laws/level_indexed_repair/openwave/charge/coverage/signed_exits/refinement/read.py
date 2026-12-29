"""Reconstruct a signed boundary response from paid Level 1 observer records."""

import gzip
import json
from collections import deque
from fractions import Fraction as F
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
SINK = 160
SECTORS = bytes(w % 8 for w in range(256))
PAYLOADS = bytes(w // 8 for w in range(256))
DISCARD = [bytes(w for w in range(256) if w % 8 != k) for k in range(6)]


def local(word, first):
    """The six dated contact counts and next door from one local book."""
    sectors = word.translate(SECTORS)
    assert all(k < 6 for k in set(sectors))
    out = sectors.translate(None, b"\x03\x04\x05")
    if first is None:
        first = out[0]
    cycle = bytes((first, (first + 1) % 3, (first + 2) % 3))
    assert out == (cycle * ((len(out) + 2) // 3))[: len(out)]
    return [sectors.count(bytes([k])) for k in range(6)], (first + len(out)) % 3


def verify_payloads(books, roster):
    """Compare each ordered, marked issue stream to its recipient's dated stream."""
    for u, (neighbours, _) in roster.items():
        for k, v in enumerate(neighbours):
            if v != SINK:
                j = roster[v][1].index(u)
                assert books[u].translate(PAYLOADS, DISCARD[k]) == books[v].translate(
                    PAYLOADS, DISCARD[3 + j]
                )


def counters(counts, roster, opening, grants):
    exits = {}
    for u, (neighbours, senders) in roster.items():
        c = counts[u]
        assert len(c) == 6 and all(type(n) is int and n >= 0 for n in c)
        assert opening + grants.get(u, 0) + sum(c[3:]) - sum(c[:3]) == 1
        for k, v in enumerate(neighbours):
            if v == SINK:
                assert u not in exits
                exits[u] = c[k]
            else:
                assert c[k] == counts[v][3 + roster[v][1].index(u)]
        for j, sender in enumerate(senders):
            assert sender != -1 or c[j + 3] == 0
    assert sorted(exits) == list(range(152, 158))
    return exits


def signed(u):
    return 1 if u % 2 == 0 else -1


def solve(roster, sink=SINK):
    """Eliminate over exact rationals in the lane-odd sector."""
    homes = sorted(u // 2 for u in roster if u % 2 == 0)
    rows = []
    for i in homes:
        near = roster[2 * i][0]
        assert roster[2 * i + 1][0] == [(v ^ 1) if v != sink else sink for v in near]
        assert all(v == sink or v % 2 == 1 for v in near)
        row = [F(3 * (i == j) + near.count(2 * j + 1)) for j in homes]
        rows.append(row + [F(near.count(sink))])
    size = len(homes)
    for i in range(size):
        assert rows[i][i]
        for j in range(i + 1, size):
            if rows[j][i]:
                c = rows[j][i] / rows[i][i]
                for k in range(i, size + 1):
                    rows[j][k] -= c * rows[i][k]
    x = [F(0) for _ in homes]
    for i in reversed(range(size)):
        x[i] = (
            rows[i][-1] - sum(rows[i][j] * x[j] for j in range(i + 1, size))
        ) / rows[i][i]
    h = {
        2 * i + k: signed(k) * v for i, v in zip(homes, x, strict=True) for k in (0, 1)
    }
    prices = {}
    for u, (neighbours, _) in roster.items():
        delta = [h[u] - (h[v] if v != sink else signed(u)) for v in neighbours]
        assert sum(delta) == 0
        prices[u] = (0, delta[0], delta[0] + delta[1])
    # Maximum principle: a maximum of the difference of two solutions propagates
    # along all working contacts until it hits the same grounded boundary.
    seen = {u for u, (near, _) in roster.items() if sink in near}
    for _ in roster:
        seen |= {u for u, (near, _) in roster.items() if any(v in seen for v in near)}
    assert seen == set(roster)
    return h, prices


def collector_rotation(roster, h):
    """Extend one cyclic collector-side permutation through the observed triples."""
    collector = 79
    ring = {}
    for u, (near, _) in roster.items():
        if u % 2 == 0:
            ring[u // 2] = [collector if v == SINK else v // 2 for v in near]
    ring[collector] = sorted(i for i, near in ring.items() if collector in near)
    assert ring[collector] == [76, 77, 78]
    image = {collector: collector, 76: 77}
    todo = deque([(collector, 76)])
    visited = set()
    while todo:
        u, v = todo.popleft()
        if u in visited:
            continue
        visited.add(u)
        fu, fv = image[u], image[v]
        a, b = ring[u].index(v), ring[fu].index(fv)
        for offset in range(3):
            n = ring[u][(a + offset) % 3]
            fn = ring[fu][(b + offset) % 3]
            assert image.setdefault(n, fn) == fn
            todo.append((n, u))
    assert len(set(image.values())) == len(image) == 80
    assert all(image[image[image[i]]] == i for i in ring)
    assert all(h[2 * i] == h[2 * image[i]] for i in ring if i != collector)
    return image


def level_zero_reference():
    prior = HERE.parents[1] / "event_balance/portable_charge/receipts.json.gz"
    bank = json.loads(gzip.decompress(prior.read_bytes()))["19"]
    roster = {int(u): row for u, row in bank["roster"].items()}
    h, _ = solve(roster, sink=40)
    assert bank["placement"] == 1 and h[0] == F(1, 27)
    assert {v / h[0] for v in h.values()} == {-11, -3, -1, 1, 3, 11}
    for u in (0, 1):
        record = bank["sources"][str(u)]
        signed_out = 0
        for v, (near, _) in roster.items():
            if 40 in near:
                tape = bytes.fromhex(record["words"][str(v)])
                signed_out += signed(v) * tape.translate(SECTORS).count(
                    bytes([near.index(40)])
                )
        assert record["dose"] == 162 and signed_out == signed(u) * 6
        assert F(signed_out, record["dose"]) == h[u]
    return h[0]


def audit():
    archive = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    assert archive["opening"] == [1, 1, 5007, 4, 79]
    assert archive["homeNames"] == list(range(80))
    roster = {int(u): ports for u, ports in archive["roster"].items()}
    assert set(roster) == set(range(158))
    cold = {int(u): bytes.fromhex(w) for u, w in archive["cold"].items()}
    assert set(cold) == set(roster)
    verify_payloads(cold, roster)
    start, cold_counts = {}, {}
    for u, word in cold.items():
        cold_counts[u], start[u] = local(word, None)
        assert min(cold_counts[u][:3]) > 0
    cold_exits = counters(cold_counts, roster, 4, {})
    assert sum(cold_exits.values()) == 3 * 158
    h, prices = solve(roster)
    rot = collector_rotation(roster, h)
    bound = sum(max(p) - min(p) for p in prices.values())
    assert bound == F(300864, 25703)
    assert level_zero_reference() == F(1, 27)
    standard = h[0]
    assert standard == F(-167, 25703)
    normalized = {u: v / standard for u, v in h.items()}
    integral = sum(r.denominator == 1 for r in normalized.values())
    assert integral == 20 and set(r.denominator for r in normalized.values()) == {
        1,
        167,
    }
    nums = {u: int(v * 25703) for u, v in h.items()}
    assert all(F(n, 25703) == h[u] and n % 2 == 1 for u, n in nums.items())
    assert gcd(*nums.values()) == 1 and min(map(abs, nums.values())) == 121
    # No one or three of the signed point weights attain the primitive numerator.
    # An even number of odd numerators gives an even sum.
    weights = set(nums.values())
    assert 1 not in weights and all(
        1 - a - b not in weights for a in weights for b in weights
    )
    assert normalized[10] == F(-305, 167) and normalized[11] == F(305, 167)
    results = {}
    expected = {
        "source0": {0: 25703},
        "source1": {1: 25703},
        "source10": {10: 25703},
        "source11": {11: 25703},
        "five": {u: 1 for u in (86, 28, 11, 80, 82)},
    }
    assert set(archive["batches"]) == set(expected)
    for name, record in archive["batches"].items():
        grants = {int(u): n for u, n in record["grants"].items()}
        assert grants == expected[name]
        counts = {int(u): row for u, row in record["counts"].items()}
        assert set(counts) == set(roster)
        exits = counters(counts, roster, 1, grants)
        assert sum(exits.values()) == sum(grants.values())
        traces = {int(u): bytes.fromhex(w) for u, w in record["words"].items()}
        assert set(traces) == set(exits) | set(grants)
        finish = {}
        for u, c in counts.items():
            # A paid cyclic rotor issues through these three doors in strict rotation.
            n = sum(c[:3])
            assert all(c[(start[u] + j) % 3] == (n + 2 - j) // 3 for j in range(3))
            finish[u] = (start[u] + n) % 3
            if u in traces:
                assert local(traces[u], start[u]) == (c, finish[u])
        for su, readings in record["sourceClocks"].items():
            u = int(su)
            assert readings == [
                len(cold[u]),
                sum(cold_counts[u][3:]),
                sum(cold_counts[u][3:]) + sum(counts[u][3:]),
            ]
        assert set(map(int, record["sourceClocks"])) == set(grants)
        raw = sum(signed(u) * n for u, n in exits.items())
        remainder = sum(prices[u][finish[u]] - prices[u][start[u]] for u in roster)
        predicted = sum(n * h[u] for u, n in grants.items())
        assert raw + remainder == predicted and abs(remainder) <= bound
        results[name] = (
            list(exits[u] for u in sorted(exits)),
            raw,
            remainder,
            sum(sum(c[:3]) for c in counts.values()),
            sum(finish[u] != start[u] for u in roster),
        )
    assert [results[n][1] for n in expected if n != "five"] == [-167, 167, 303, -305]
    assert sum(h[u] for u in expected["five"]) == F(1, 25703)
    return h, rot, integral, results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    h, rot, integral, results = audit()
    print(
        f"Source 0 {h[0]}; {integral}/{len(h)} integral; "
        f"{len(set(map(abs, h.values())))} distinct magnitudes; correction bound 300864/25703."
    )
    for name, (outlets, raw, correction, tasks, turned) in sorted(results.items()):
        print(
            f"{name}: {outlets}, signed {raw}, correction {correction}, "
            f"{tasks} payments, {turned} different closing doors"
        )
