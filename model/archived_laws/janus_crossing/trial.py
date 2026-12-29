"""Full settlements and receipts. Forecasts use only selected word products."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

from ..janus_carry.trial import encoded, neighbours
from . import law, reader, clock, arrival, echo, recovery

RECORD = Path(__file__).with_name("results.json")


def signals(books):
    channels = []
    for authors in zip(*books, strict=True):
        if authors[0].reply is None:
            break
        row = [law.products(e.reply) for e in authors]
        channels.append(
            tuple(sum(v[c] << i for i, v in enumerate(row)) for c in (0, 1))
        )
    assert channels[0][0] == channels[0][1]
    return (
        channels[0][0],
        tuple(a for a, b in channels[1:]),
        tuple(b for a, b in channels[1:]),
    )


def check(books, near):
    for h, log in enumerate(books):
        seen = {h}
        ring = {h}
        for r, e in enumerate(log):
            assert e.tick == r and (e.reply is None) == (r == len(log) - 1)
            assert len(e.new) == len(ring)
            assert dict(e.new) == {j: books[j][0].reply for j in ring}
            assert e.received == (
                tuple((j, books[j][r - 1].reply) for j in near[h]) if r else ()
            )
            if e.reply is not None:
                assert ring and len(e.reply) == 6
                assert all(
                    p.x * p.y == p.w and abs(p.w) == 1 and p.q in range(12)
                    for p in e.reply
                )
            ring = {j for i in ring for j in near[i]} - seen
            seen.update(ring)
        assert not ring and len(seen) == len(books)


class Batch:
    def __init__(self, level, start):
        self.level = level
        self.first = start
        self.count = 0
        self.near = neighbours(level)
        self.pages = sha256()
        self.journals = sha256()

    def book(self, **prepare):
        seed = self.first + self.count
        books = law.settle(self.level, seed, order=seed % 3, **prepare)
        self.count += 1
        check(books, self.near)
        self.pages.update(encoded(books))
        self.journals.update(sha256(repr(books).encode("ascii")).digest())
        u, a, b = signals(books)
        assert prepare.get("opening", u) == u
        assert prepare.get("launch", (a[0], b[0])) == (a[0], b[0])
        return books

    def run(self, **prepare):
        return signals(self.book(**prepare))

    def receipt(self, scores):
        return dict(
            first=self.first,
            count=self.count,
            pages=self.pages.hexdigest(),
            journals=self.journals.hexdigest(),
            scores=scores,
        )


def error(x, y):
    return sum((a ^ b).bit_count() for a, b in zip(x, y, strict=True))


def ordinary(level):
    batch = Batch(level, 14600000 + level * 1000)
    near = batch.near
    n = len(near)
    last = (2, 4)[level]
    scores = Counter()
    for _ in range(16):
        u, a, b = batch.run()
        assert a == reader.forecast(near, u, a[0], a[0] ^ b[0], len(a) - 1)
        delta = clock.difference(a, b)
        scores["restored"] += recovery.measures(near, u, delta)
        if level:
            for count, homes in enumerate(recovery.witness_counts(near, u)):
                scores[f"extra_{count}"] += homes
            scores["recovery_control_miss"] += recovery.compare(near, delta)
            for h in range(n):
                word = clock.local(delta, h)
                scores["clock_control_miss"] += sum(
                    x != y
                    for x, y in zip(recovery.last_two(word[:9]), word[9:], strict=True)
                )
        d = reader.infer(near, u, a[: last + 1])
        if d is None:
            scores["unresolved"] += 1
            continue
        scores["identified"] += 1
        scores["withheld"] += n * (len(a) - last - 1)
        predictions = {}
        for mode in ("cross", "free", "static", "simultaneous"):
            estimate = reader.forecast(near, u, a[0], d, len(a) - 1, mode)
            scores[mode] += error(estimate[last + 1 :], a[last + 1 :])
            predictions[mode] = estimate
        # The single extra reading resolves the common reversal.
        if (d ^ a[0] ^ b[0]) & 1:
            d ^= (1 << n) - 1
        other = reader.forecast(near, u, a[0] ^ d, d, len(a) - 1)
        scores["second"] += len(a) * n - 1
        scores["second_miss"] += error(other, b)
        assert a == predictions["cross"] and b == other
    return batch.receipt(dict(scores))


def first_change(trace, h):
    return next((t for t, x in enumerate(trace) if x >> h & 1), None)


def triplet(traces, adj):
    return [first_change(traces[i], j) for i, j in combinations(adj, 2)]


def bank(level, single):
    start = (14604000 if single else 14602000) + 1000 * level
    batch = Batch(level, start)
    near = batch.near
    n = len(near)
    if single:
        u, d = 0, 1
    else:
        u, a, b = signals(law.settle(level, 14600000 + 1000 * level))
        d = a[0] ^ b[0]
    traces = []
    simultaneous = []
    scores = Counter()
    for i in range(n):
        v = 1 << i
        _, a, b = batch.run(opening=u, launch=(v, d ^ v))
        steps = len(a) - 1
        assert reader.forecast(near, u, v, d, steps) == a
        assert reader.forecast(near, u, d ^ v, d, steps) == b
        test = reader.forecast(near, u, v, d, steps, "simultaneous")
        simultaneous.append(test)
        for j, past in enumerate(traces):
            for t in range(1, len(a)):
                scores["predictions"] += 1
                scores["active"] += past[t] >> i & 1
                scores["miss"] += (past[t] >> i ^ a[t] >> j) & 1
                scores["simultaneous_miss"] += (
                    simultaneous[j][t] >> i ^ test[t] >> j
                ) & 1
        traces.append(a)
    inferred = reader.from_pairs(near, [a[1:3] for a in traces])
    assert inferred is not None and d ^ inferred in (0, (1 << n) - 1)
    for i, a in enumerate(traces):
        scores["later"] += (len(a) - 3) * n
        for mode in ("cross", "static"):
            other = reader.forecast(near, u, 1 << i, inferred, len(a) - 1, mode)
            assert other[:3] == a[:3]
            scores[mode] += error(other[3:], a[3:])
    if single:
        scores["first"] = triplet(traces, near[0])
    return batch.receipt(dict(scores))


def quiet(level):
    batch = Batch(level, 14606000 + 1000 * level)
    adj = batch.near[0]
    traces = {}
    for i in adj:
        v = 1 << i
        _, a, b = batch.run(opening=0, launch=(v, v))
        assert a == b == reader.forecast(batch.near, 0, v, 0, len(a) - 1, "free")
        traces[i] = a
    return batch.receipt(dict(first=triplet(traces, adj)))


TIMING = (
    ("one_way", clock.one_way, 14608000),
    ("return", clock.round_trip, 14609000),
    ("clock", clock.clocks, 14610000),
    ("dwell", arrival.dwell, 14611000),
    ("front", arrival.front, 14612000),
    ("echo", echo.compare, 14613000),
)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable settlement checks")
    results = {}
    for level in (0, 1):
        for label, experiment in (
            ("ordinary", ordinary),
            ("quiet", quiet),
            ("source", lambda i: bank(i, True)),
            ("mixed", lambda i: bank(i, False)),
        ):
            key = label + str(level)
            results[key] = experiment(level)
            print(key, results[key]["scores"], flush=True)
    for label, experiment, seed in TIMING:
        results[label] = experiment(Batch(1, seed))
        print(label, results[label]["scores"])
    RECORD.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
