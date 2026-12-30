"""Test fixed one-payer receipt clocks at R and B on eight signed release records."""

from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path
import gzip
import json
import sys

F, R, B = 62737, 62742, 62832
KEYS = ("52/0", "52/1", "48/0", "48/1", "56/0", "56/1", "60/0", "60/1")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def joined_panel(short, outside, labelled, key):
    roster = labelled["0/2/three/prompt"]["chart"]
    small = {station: short[key + "/2/three"]["books"][station] for station in roster}
    wide = outside[key]["books"]
    assert (len(small), len(wide), len(small.keys() & wide.keys())) == (17, 51, 11)
    combined = small.copy()
    for station, book in wide.items():
        assert combined.setdefault(station, book) == book

    # On the two priced flights compare the marked preparation directly, removing labels.
    if key.startswith("52/"):
        run = labelled[key.split("/")[1] + "/2/three/prompt"]
        for station, (outgoing, incoming, book) in small.items():
            assert [outgoing, incoming] == run["chart"][station]
            assert bytes.fromhex(book) == bytes(
                x % 8 for x in bytes.fromhex(run["cuts"]["zero"][station])
            )

    words = {}
    payers = {}
    for station, (outgoing, incoming, book) in combined.items():
        payers[int(station)] = sorted(incoming)
        words[int(station)] = [
            outgoing[x] if x < 3 else -incoming[x - 3] for x in bytes.fromhex(book)
        ]
    assert len(words) == 57
    return words, payers


class Order:
    def __init__(self, words):
        self.successors = []
        self.receipts = defaultdict(list)
        issued = defaultdict(list)
        indegree = []

        def edge(a, b):
            self.successors[a].append(b)
            indegree[b] += 1

        for receiver, word in words.items():
            for entry, peer in enumerate(word, 1):
                node = len(self.successors)
                self.successors.append([])
                indegree.append(0)
                if entry > 1:
                    edge(node - 1, node)
                if peer > 0 and peer in words:
                    issued[receiver, peer].append(node)
                if peer < 0 and -peer in words:
                    self.receipts[receiver, -peer].append(node)

        assert issued.keys() == {(payer, receiver) for receiver, payer in self.receipts}
        for (receiver, payer), payments in self.receipts.items():
            for a, b in zip(issued[payer, receiver], payments, strict=True):
                edge(a, b)

        queue = deque(i for i, n in enumerate(indegree) if n == 0)
        self.order = []
        while queue:
            node = queue.popleft()
            self.order.append(node)
            for successor in self.successors[node]:
                indegree[successor] -= 1
                if indegree[successor] == 0:
                    queue.append(successor)
        assert len(self.order) == len(indegree)

    def ancestors(self, observer, payer):
        latest = [0] * len(self.order)
        for i, node in enumerate(self.receipts[observer, payer], 1):
            latest[node] = i
        for node in self.order:
            ordinal = latest[node]
            for successor in self.successors[node]:
                if ordinal > latest[successor]:
                    latest[successor] = ordinal
        return latest

    def verify_path(self, start, finish):
        receiver, payer, ordinal = start
        source = self.receipts[receiver, payer][ordinal - 1]
        receiver, payer, ordinal = finish
        target = self.receipts[receiver, payer][ordinal - 1]
        # Independent graph walk for the printed contradicting endpoint comparisons.
        queue = deque([source])
        seen = {source}
        while queue:
            u = queue.popleft()
            if u == target:
                return
            for v in self.successors[u]:
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
        raise ValueError((start, finish))


def cross(limits, marks):
    return {(limits[node], i) for i, node in enumerate(marks, 1) if limits[node]}


def rate_bounds(lower, upper):
    """Eliminate the phase from i < b + jt and b + kt < l."""
    numerator_lo, denominator_lo = 0, 1
    numerator_hi, denominator_hi = 0, 0
    for i, j in lower:
        for k, later_r in upper:
            slope = j - k
            intercept = i - later_r
            if slope == 0 and intercept >= 0:
                return None
            if slope > 0 and intercept * denominator_lo > numerator_lo * slope:
                numerator_lo, denominator_lo = intercept, slope
            if slope < 0 and (
                denominator_hi == 0
                or (-intercept) * denominator_hi < numerator_hi * (-slope)
            ):
                numerator_hi, denominator_hi = -intercept, -slope
    assert denominator_hi > 0
    return Fraction(numerator_lo, denominator_lo), Fraction(
        numerator_hi, denominator_hi
    )


def phase_bounds(data, t):
    lower, upper = data
    return max(i - j * t for i, j in lower), min(
        later_r - k * t for k, later_r in upper
    )


def fit(data):
    interval = rate_bounds(*data)
    if interval is None or interval[0] >= interval[1]:
        return None
    t = Fraction(1) if interval[0] < 1 < interval[1] else sum(interval) / 2
    lo, hi = phase_bounds(data, t)
    assert lo < hi
    return t, (lo + hi) / 2


def agrees(data, fit):
    t, phase = fit
    lo, hi = phase_bounds(data, t)
    return lo < phase < hi


def union(data, keys):
    return [set().union(*(data[key][side] for key in keys)) for side in range(2)]


def summarize(arms):
    small = load(arms.parent / "books.json.gz")
    outside = load(arms / "flights.json.gz")
    labelled = load(arms.parents[1] / "survey.json.gz")
    result = defaultdict(dict)

    for key in KEYS:
        words, payers = joined_panel(small, outside, labelled, key)
        order = Order(words)
        predecessors = {
            (u, p): order.ancestors(u, p) for u in (R, B) for p in payers[u]
        }
        assert set(payers[R]) == {F, 62739, 62741} and set(payers[B]) == {
            F,
            62793,
            62839,
        }
        for p in payers[R]:
            for q in payers[B]:
                result[p, q][key] = (
                    cross(predecessors[R, p], order.receipts[B, q]),
                    cross(predecessors[B, q], order.receipts[R, p]),
                )

        def rt(n):
            return R, F, n

        def bt(n):
            return B, 62839, n

        if key == "48/1":
            order.verify_path(bt(196), rt(198))
            order.verify_path(rt(267), bt(264))
        if key == "60/1":
            order.verify_path(rt(1), bt(2))
            order.verify_path(bt(238), rt(240))

    survivors = {}
    viable = defaultdict(list)
    for pair, data in sorted(result.items()):
        train = data[KEYS[0]]
        for key in KEYS:
            interval = rate_bounds(*data[key])
            if interval is not None and interval[0] < interval[1]:
                viable[key].append(pair)
        interval = rate_bounds(*train)
        frozen = fit(train)
        print(pair, "52/0 rate bounds", *(str(v) for v in interval))
        if frozen:
            passed = [key for key in KEYS[1:] if agrees(data[key], frozen)]
            survivors[pair] = (frozen, passed)
            print(
                "   frozen (rate, phase)",
                *(str(v) for v in frozen),
                "held passes",
                *passed,
            )

    assert all(set(viable[key]) == {(F, F), (F, 62839)} for key in KEYS)
    assert set(survivors) == {(F, F), (F, 62839)}
    assert survivors[F, F] == ((1, Fraction(1, 2)), list(KEYS[1:]))
    assert survivors[F, 62839][1] == ["52/1", "56/0"]

    separate = result[F, 62839]
    for key in KEYS:
        lo, hi = rate_bounds(*separate[key])
        assert lo < hi
        print("B funded by 62839", key, lo, hi)
    bounds = rate_bounds(*union(separate, KEYS[:2]))
    print("two priced flights, same rate and phase, allowable rates", *bounds)
    assert bounds == (Fraction(191, 189), Fraction(214, 211))
    assert rate_bounds(*separate["48/1"])[0] == Fraction(69, 68)
    assert rate_bounds(*separate["60/1"])[1] == Fraction(239, 236)
    assert Fraction(239, 236) < Fraction(69, 68)
    common = rate_bounds(*union(result[F, F], KEYS))
    print("common payer, all eight, same rate and phase, allowable rates", *common)
    assert common == (Fraction(301, 302), Fraction(303, 302))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 -IBS payers.py [OUTSIDE_ARMS]")
    if len(sys.argv) == 2:
        arms = Path(sys.argv[1])
    else:
        from runpy import run_path

        source = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
        arms = source["m"]["TRAIN"] / "on_ticket/outside/arms"
    summarize(arms)
