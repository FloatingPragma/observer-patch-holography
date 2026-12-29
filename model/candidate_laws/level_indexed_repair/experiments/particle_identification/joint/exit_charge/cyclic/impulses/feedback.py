"""Close the rim feedback loop using only measured first exits and catcher service."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "read.py"))
T, OLD = R["T"], R["OLD"]
add, panel = T["add"], R["panel"]
EMPTY = (0,) * 6


def combine(x, y, sign=1):
    return tuple(i + sign * j for i, j in zip(x, y, strict=True))


def deposits(sites):
    sites = tuple(sites)
    return tuple(sites.count(i) for i in range(6))


def refunds(counts, door):
    # The inward payment is the door-th issue, hence receipt number door + 1.
    return tuple(max(0, (n + 2 - door) // 3) for n in counts)


class Response:
    def __init__(self):
        self.archive, self.shifts, self.signature, coordinates = T["instrument"]()
        self.hands = {q: h for h, q in coordinates.items()}
        self.blank = {v: k for k, v in R["expected"](self.signature).items()}

    def displacement(self, grants):
        return add(*(T["scale"](n, d) for n, d in zip(grants, self.shifts, strict=True)))

    @lru_cache(maxsize=16384)
    def isolated(self, start, grants):
        q = start
        counts = [0] * 6
        for i, n in enumerate(grants):
            for _ in range(n):
                counts[self.signature[q][2*i]] += 1
                q = add(q, self.shifts[i])
        return tuple(counts)

    def close(self, start, door, grants, preload=EMPTY):
        returns = EMPTY
        while True:
            hits = self.isolated(start, combine(grants, returns))
            proposed = combine(refunds(combine(preload, hits), door), refunds(preload, door), -1)
            if returns == proposed:
                return hits
            assert all(i <= j for i, j in zip(returns, proposed, strict=True))
            # With arbitrary preload there can be one immediate refund per
            # exit, then each additional refund there needs three receipts.
            assert sum(returns) < sum(proposed) <= sum(grants) + 6
            returns = proposed

    def predict(self, start, door, grants):
        preparation = self.close(start, door, grants)
        probes = []
        for i in range(6):
            previous = preparation
            for n in (1, 2):
                new = self.close(start, door, combine(grants, deposits([i] * n)))
                probes.append(combine(new, previous, -1))
                previous = new
        return preparation, tuple(probes)

    def inverse(self, observed):
        # No menu or initial conditions. Each continuation has its own
        # outgoing and returning receipts. Impose all their constraints.
        candidates = set(self.signature)
        for k, (exits, returns) in enumerate(observed):
            if k % 2 == 0:
                given, counts = EMPTY, EMPTY
            given = combine(given, combine(deposits([k // 2]), returns))
            counts = combine(counts, exits)
            candidates = {q for q in candidates if self.isolated(q, given) == counts}
        return candidates


def exterior(frame, ring, rim, roster):
    """Project onto the six catcher books. Detect any additional source."""
    hits, returns = [], []
    for u, v in zip(ring, rim, strict=True):
        doors, slots = roster[str(v)]
        book = bytes.fromhex(frame.get(str(v), ""))
        assert all(w < 3 or (w < 6 and slots[w - 3] == u) for w in book)
        hits.append(book.count(3 + slots.index(u)))
        returns.append(book.count(doors.index(u)))
    return tuple(hits), tuple(returns)


def read_frames(data, table):
    raw = R["decode_frames"](data, table.archive)
    result = []
    for frame, (issued, paid_back) in zip(data["frames"], raw, strict=True):
        pair = exterior(frame, data["ring"], data["rim"], data["roster"])
        assert pair == (tuple(issued), tuple(paid_back))
        result.append(pair)
    return result


def compare(table, data, ties=None):
    frames = read_frames(data, table)
    forward, inverse, blind = Counter(), Counter(), Counter()
    menu = {arm: deposits(i for c in arm for i in T["BATCH"][c]) for arm in R["MENU"]}
    for index, (inward, runs, trials) in enumerate(data["rows"]):
        assert inward == bool(index % 2)
        door = 1 if inward else 3

        def measurements(arm):
            return tuple(frames[f] for pair in trials[arm] for f in pair)

        if not inward:
            start = table.blank[tuple(x for x, _ in measurements(""))]
        expected = {g: table.predict(start, door, g) for g in set(menu.values())}
        paid = {"": (EMPTY, EMPTY)}
        for arm, grants in menu.items():
            predicted, answer = expected[grants]
            if arm:
                paid[arm] = tuple(
                    combine(a, b)
                    for a, b in zip(paid[arm[:-1]], frames[runs[arm]], strict=True)
                )
            exits, returns = paid[arm]
            assert exits == predicted and returns == refunds(predicted, door)
            observed = measurements(arm)
            word = tuple(x for x, _ in observed)
            assert word == answer
            forward[door] += 1

            # Withhold the actual preparation, observations of the other half
            # of the rim, and all refunds. Only show the matched blank and probes.
            for parity in (0, 1, None):
                view = word if parity is None else panel(word, parity)
                compatible = [
                    g for g, (_, w) in expected.items()
                    if (w if parity is None else panel(w, parity)) == view
                ]
                effects = {table.displacement(g) for g in compatible}
                assert table.displacement(grants) in effects
                reports = {expected[g][1] for g in compatible}
                blind[door, parity, len(effects) == 1, len(reports) == 1] += 1

            # No menu. Infer the post-launch class, then debit actual returns.
            end = table.inverse(observed)
            inferred = {add(q, T["scale"](-1, table.displacement(returns))) for q in end}
            assert add(start, table.displacement(grants)) in inferred
            inverse[door, len(end)] += 1
            if len(end) > 1 and ties is not None:
                ties.append((index, arm, door, exits, end, word))
    return forward, blind, inverse


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(*compare(Response(), OLD["load"](HERE / "books.json.gz")), sep="\n")
