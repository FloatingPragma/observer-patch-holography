"""Audit complementary payment records without importing a simulator."""

from collections import Counter
from functools import cache
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FILE = HERE / "mirror.json.gz"
region = run_path(str(HERE / "gap_region.py"))
near = region["neighbours"]


class Chart:
    def __init__(self, level):
        self.home, self.radius, self.end = {5: (1017, 15, 7), 202: (32590, 25, 12)}[level]
        self.distance = region["region"](self.home, self.radius)
        self.inside = sorted(h for h, d in self.distance.items() if d <= self.end)
        assert not any(h % 257 == 139 for h in self.distance)
        depth = 5 if level == 5 else 8
        assert max(self.distance) < 4**depth
        for ell in range(depth, 203):
            assert not region["grid"]["protected"](ell).intersection(self.distance)
        self.image = {self.home: self.home}
        self.offset = {self.home: 0}
        for h, r in sorted(self.distance.items(), key=lambda item: item[1]):
            if r == self.radius:
                continue
            for k, v in enumerate(near(h)):
                j = (self.offset[h] - k) % 3
                w = near(self.image[h])[j]
                assert abs(self.distance[v] - r) == 1
                assert region["grid"]["peer"]({}, depth, h, k) == (v, near(v).index(h))
                assert self.image.setdefault(v, w) == w
                a = (near(v).index(h) + near(w).index(self.image[h])) % 3
                assert self.offset.setdefault(v, a) == a
        for h, v in self.image.items():
            assert self.image[v] == h and self.distance[h] == self.distance[v]

    def sparse(self, h):
        return 2 * h + self.distance[h] % 2

    def busy(self, h):
        return self.sparse(self.image[h]) ^ 1


@cache
def chart(level):
    return Chart(level)


def trials():
    for level, seeds, check in (
        (5, range(86001, 86013), 86037),
        (202, range(86013, 86037), 86038),
    ):
        for seed in seeds:
            yield level, seed, ("pair", "first", "second", "shift")
        yield level, check, ("two", "three")


EXTRA = HERE / "mirror_turns.json.gz"
# First previously unseen senders in the initial sparse comparison.
TURNS = {
    86002: 1018, 86007: 1010, 86009: 1023, 86012: 971,
    86013: 32065, 86014: 32068, 86016: 32588, 86022: 32068,
    86023: 32588, 86027: 32589, 86028: 32589, 86031: 32065,
    86033: 32583, 86034: 32588, 86035: 32066, 86036: 32393,
}


def design(extra):
    if not extra:
        for level, seed, modes in trials():
            yield level, seed, modes, None
        return
    modes = ("first", "second", "pair")
    for seed, station in TURNS.items():
        for by in (1, 2):
            yield 5 if seed <= 86012 else 202, seed, modes, (station, by)
    for seed in range(86039, 86057):
        yield 5 if seed <= 86044 else 202, seed, modes, None


def receipts(c, high):
    """Home keys are on the sparse chart. Each list comes from one busy receiver."""
    series = {}
    for h, row in zip(c.inside, high, strict=True):
        inlet = sorted(near(c.image[h]))
        ops = [byte & 7 for byte in bytes.fromhex(row)]
        series[h] = []
        for incoming, block in groupby(ops, key=lambda k: k >= 3):
            if incoming:
                senders = [inlet[k - 3] for k in block]
                assert senders == sorted(set(senders))
                series[h].append(tuple(c.image[v] for v in senders))
    return series


def missing(c, high, start):
    """Busy receipts alone. A blank would invalidate the local ordinal."""
    series = receipts(c, high)
    out = []
    for t in range(start + 1, c.end + 1):
        gap = []
        for h in c.inside:
            r = c.distance[h]
            if r > t or (r - t) % 2:
                continue
            index = (t - start - 1) // 2
            senders = series[h][index]
            gap.extend((v, h) for v in near(h) if v not in senders)
        out.append(sorted(gap))
    return out


def payments(c, low, start, units):
    """Advance through recorded sparse issues and check each recipient's book."""
    words = {h: [b & 7 for b in bytes.fromhex(row)]
             for h, row in zip(c.inside, low, strict=True)}
    index = Counter()
    origin, = (h for h, row in words.items() if row and row[0] < 3)
    assert c.distance[origin] == start
    active = Counter({origin: units})
    history = []
    for t in range(start + 1, c.end + 1):
        paid = []
        for u, count in active.items():
            for _ in range(count):
                side = words[u][index[u]]
                assert side < 3
                index[u] += 1
                paid.append((u, near(u)[side]))
        assert len(set(paid)) == len(paid) == units
        for u, v in sorted(paid):
            assert c.distance[v] <= t
            assert words[v][index[v]] == 3 + sorted(near(v)).index(u)
            index[v] += 1
        history.append(sorted(paid))
        active = Counter(v for u, v in paid)
    assert all(index[u] == len(row) for u, row in words.items())
    return history


def combine(left, right, extra=None):
    """Combine the two single histories. Additional issues are opt-in."""
    first = {}
    for stream in (left, right):
        used = Counter()
        for ((u, v),) in stream:
            side = near(u).index(v)
            assert (first.setdefault(u, side) + used[u]) % 3 == side
            used[u] += 1
    return route(first, [s[0][0][0] for s in (left, right)], len(left), extra)


def route(first, starts, length, extra=None):
    """Stop when a required direction is missing, or ask for just that issue."""
    here = Counter(starts)
    total = Counter()
    forecast = []
    for _ in range(length):
        need = here.keys() - first.keys()
        if need and extra is None:
            break
        for u in sorted(need):
            first[u] = extra(u)
        edges = []
        for u, count in here.items():
            for _ in range(count):
                edges.append((u, near(u)[(first[u] + total[u]) % 3]))
                total[u] += 1
        here = Counter(v for u, v in edges)
        forecast.append(sorted(edges))
    return forecast


def first_change(additive, predicted):
    for t, (a, b) in enumerate(zip(additive, predicted), 2):
        if a != b:
            return t, "together" if a[0][0] == a[1][0] else "apart"
    assert len(predicted) == len(additive)
    return None, "none"


def clock_check(c, group):
    controls = {}
    for mode, units in (("two", 2), ("three", 3)):
        pages = group[mode][2]
        data = receipts(c, pages["high"])
        low = payments(c, pages["low"], 0, units)
        assert all(v == c.home for _, v in low[1])
        # A fresh third neighbour can still pay home on the second return.
        assert sum(v == c.home for _, v in low[3]) == 3 - units
        # The second side after the forced return cannot receive on either
        # early return. Take fixed witnesses on the first two spokes.
        quiet = [near(v)[(near(v).index(c.home) + 2) % 3] for v in near(c.home)[:2]]
        assert len(set(quiet)) == 2
        for h in quiet:
            assert c.distance[h] == 2 and list(map(len, data[h][:2])) == [3, 3]
        counts = list(map(len, data[c.home]))
        if units == 2:
            assert missing(c, pages["high"], 0) == low
            assert counts[:2] == [1, 2]
        else:
            assert counts[0] == 3 and len(counts) < c.end // 2
        controls[mode] = [counts, [c.busy(h) for h in quiet[:2]]]
    return controls


def compare(c, group):
    """Read both singles and all busy records before scoring a sparse pair."""
    result = Counter()
    arms = []
    for mode in ("first", "second"):
        pages = group[mode][2]
        forecast = missing(c, pages["high"], 1)
        singles = payments(c, pages["low"], 1, 1)
        assert forecast == singles
        arms.append(singles)
    additive = [sorted(a + b) for a, b in zip(*arms, strict=True)]
    prediction = combine(*arms)
    when, reason = first_change(additive, prediction)
    busy = missing(c, group["pair"][2]["high"], 0)
    shifted = missing(c, group["shift"][2]["high"], 0)
    pair = payments(c, group["pair"][2]["low"], 0, 2)
    assert pair == payments(c, group["shift"][2]["low"], 0, 2)
    assert busy == pair
    assert {v for u, v in pair[0]} == {s[0][0][0] for s in arms}
    assert pair[1:1 + len(prediction)] == prediction
    assert first_change(additive, pair[1:]) == (when, reason)
    assert shifted[0] != pair[0]
    meetings = [(t, a[1]) for t, (a, b) in enumerate(pair, 1) if a[1] == b[1]]
    result["cases"] = 1
    result["transfers"] = 4 * c.end - 2
    result["shift_differences"] = sum(a != b for a, b in zip(pair, shifted, strict=True))
    result["pair_advances"] = c.end - 1
    result["predicted"] = len(prediction)
    result["complete"] = int(len(prediction) == len(additive))
    result["meetings"] = len(meetings)
    result["met"] = int(bool(meetings))
    result["repeated"] = int(len(meetings) > 1)
    result["different"] = sum(a != b for a, b in zip(pair[1:], additive, strict=True))
    result[reason] = 1
    if when:
        result["further"] = 1 + len(prediction) - when
    return result, (when, reason, meetings, len(prediction))


def first_issues(c, high):
    """Report one issue side for each station, without intake order or counts."""
    return {h: next(k & 7 for k in bytes.fromhex(row) if k & 7 < 3)
            for h, row in zip(c.inside, high, strict=True)}


def decode(c, side, h):
    return (c.offset[h] + 1 - side) % 3


def from_issues(c, sides, single):
    # Both single preparations started with the centre two doors further on.
    doors = {h: decode(c, side, h) for h, side in sides.items()}
    if single:
        doors[c.home] = (doors[c.home] - 2) % 3
    return route(doors, [c.home, c.home], c.end)


def complete(c, group):
    arms = [payments(c, group[k][2]["low"], 1, 1) for k in ("first", "second")]
    high = dict(zip(c.inside, group["first"][2]["high"], strict=True))
    queries = []

    def ask(u):
        queries.append(u)
        return decode(c, next(b & 7 for b in bytes.fromhex(high[u]) if b & 7 < 3), u)

    truncated = combine(*arms)
    full = combine(*arms, extra=ask)
    pair = payments(c, group["pair"][2]["low"], 0, 2)
    assert pair[1:] == full and pair[1:1 + len(truncated)] == truncated
    assert bool(queries) == (len(truncated) < c.end - 1)
    return pair, 1 + len(truncated), queries


def additional():
    older = json.loads(gzip.decompress(FILE.read_bytes()))
    new = json.loads(gzip.decompress(EXTRA.read_bytes()))
    original, alternatives, turns = {}, {}, {}
    for level, seed, group in older:
        if "pair" not in group:
            continue
        pair, i, queries = complete(chart(level), group)
        assert bool(queries) == (seed in TURNS)
        if queries:
            assert queries[0] == TURNS[seed]
            turns[seed] = queries
            original[seed] = (group, pair, i)
            alternatives[seed] = {tuple(pair[i])}
    scores = Counter()
    for expected, (level, seed, group) in zip(design(True), new, strict=True):
        assert (level, seed, set(group)) == (expected[0], expected[1], set(expected[2]))
        c = chart(level)
        if expected[3]:
            baseline, before, i = original[seed]
            for arm in ("first", "second"):
                assert baseline[arm][2]["low"] == group[arm][2]["low"]
            pair, stop, queries = complete(c, group)
            assert queries[0] == TURNS[seed] and i == stop and pair[:i] == before[:i]
            alternatives[seed].add(tuple(pair[i]))
        else:
            blind = [from_issues(c, first_issues(c, group[k][2]["high"]), k != "pair")
                     for k in ("first", "second", "pair")]
            assert blind[0] == blind[1] == blind[2]
            pair = payments(c, group["pair"][2]["low"], 0, 2)
            assert blind[0] == pair
            scores["held"] += 1
            scores["issues"] += 2 * len(pair)
            scores["after_two"] += 2 * (len(pair) - 2)
    assert set(TURNS) == set(alternatives) and all(len(v) == 3 for v in alternatives.values())
    return turns, scores


def report():
    totals = {5: Counter(), 202: Counter()}
    details = {}
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    for expected, (level, seed, group) in zip(trials(), data, strict=True):
        assert (level, seed, set(group)) == (expected[0], expected[1], set(expected[2]))
        c = chart(level)
        if "three" in group:
            details[seed] = clock_check(c, group)
        else:
            counts, details[seed] = compare(c, group)
            totals[level].update(counts)
    return totals, details


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, examples = report()
    for level, scores in results.items():
        print(level, scores)
    for seed, row in sorted(examples.items()):
        print(seed, row)
    print(additional())
