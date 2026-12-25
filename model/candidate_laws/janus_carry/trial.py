"""Run the whole law. Only the scorer has the hidden products and test replies."""

from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

from . import law, reader

RECORD = Path(__file__).with_name("results.json")
MARKS = (0, 3, 76, 79)


def neighbours(level):
    return law.network.levels()[level][0].across.tolist()


def check(books, near):
    """Check all direct arrivals and first copies against the contact graph."""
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
                assert ring and len(e.reply) == 3
                assert all(
                    p.x * p.y == p.w and abs(p.w) == 1 and p.q in range(12)
                    for p in e.reply
                )
            ring = {j for i in ring for j in near[i]} - seen
            seen.update(ring)
        assert not ring and len(seen) == len(books)


def encoded(books):
    return bytes(
        (q << 3) + 4 * (w > 0) + 2 * (y > 0) + (x > 0)
        for group in zip(*books, strict=True)
        for entry in group
        for x, q, y, w in entry.reply or ()
    )


class Batch:
    def __init__(self, level, seed):
        self.level = level
        self.near = neighbours(level)
        self.first = seed
        self.count = 0
        self.pages = sha256()
        self.journals = sha256()

    def run(self, opening=None, launch=None, immediate=False):
        seed = self.first + self.count
        self.count += 1
        books = law.settle(
            self.level,
            seed,
            opening=opening,
            launch=launch,
            immediate=immediate,
            order=seed % 3,
        )
        check(books, self.near)
        self.pages.update(encoded(books))
        self.journals.update(sha256(repr(books).encode("ascii")).digest())
        u, v, *rest = reader.signals(books)
        assert opening is None or opening == u
        assert launch is None or launch == v
        assert tuple(rest) == reader.forecast(
            self.near, u, v, len(rest), immediate=immediate
        )
        assert all(reader.parity(q) == reader.parity(v) for q in rest)
        return books

    def receipt(self):
        return dict(
            first=self.first,
            count=self.count,
            pages=self.pages.hexdigest(),
            journals=self.journals.hexdigest(),
        )


def bit(word):
    return int(law.field(word) < 0)


def score_local(books, totals):
    # Withhold the opening, copies, first direct receipts and the final reply.
    inferred = {}
    for h, log in enumerate(books):
        own = [bit(e.reply) for e in log[1:-2]]
        inbox = [[bit(w) for j, w in e.received] for e in log[2:-1]]
        options, answers, control = reader.local(own, inbox)
        actual = bit(log[-2].reply)
        assert actual in answers
        totals["questions"] += 1
        totals["definite"] += len(answers) == 1
        totals["changed"] += len(answers) == 1 and actual != own[-1]
        totals["immediate_errors"] += control != actual
        for i, (j, _) in enumerate(log[2].received):
            inferred[h, j] = {m >> i & 1 for m in options}
    for (h, j), flags in inferred.items():
        if j < h:
            continue
        truth = bit(books[h][0].reply) ^ bit(books[j][0].reply)
        other = inferred[j, h]
        assert truth in flags and truth in other
        totals["contacts"] += 1
        totals["both"] += len(flags) == len(other) == 1
        totals["either"] += min(len(flags), len(other)) == 1


def ordinary(level):
    batch = Batch(level, 14560000 + 1000 * level)
    withheld = (2, 5)[level]
    totals = Counter()
    for _ in range(32):
        books = batch.run()
        score_local(books, totals)
        visible = reader.signals(books)[1:]
        rank, guess = reader.blind(batch.near, visible[:-withheld], withheld)
        assert guess == visible[-withheld:][: len(guess)]
        totals["full_rank"] += rank == len(books) - 1
        totals["full_future"] += len(guess) == withheld
        totals["columns"] += len(guess)
    return dict(**batch.receipt(), scores=dict(totals))


def probes(level):
    batch = Batch(level, 14562000 + 1000 * level)
    near = batch.near
    sources = reader.senders(near)
    totals = Counter()
    for k in range(4):
        baseline = law.settle(level, 14560000 + 1000 * level + k)
        u, v, *rest = reader.signals(baseline)
        pairs = {}
        for a in sources:
            pair = []
            for opening in u, u ^ (1 << a):
                books = batch.run(opening, 1 << a)
                pair.append(
                    {
                        c: bit(books[c][3].reply) ^ bit(books[c][1].reply)
                        for _, c in reader.paths(near, a)
                    }
                )
            pairs[a] = pair
            totals["changed"] += sum(x != pair[1][c] for c, x in pair[0].items())
        recovered = reader.restore(near, pairs)
        assert recovered ^ u in (0, (1 << len(near)) - 1)
        for label, options in (
            ("carry", {}),
            ("immediate", {"immediate": True}),
            ("fixed", {"frozen": True}),
        ):
            guess = reader.forecast(near, recovered, v, len(rest), **options)
            totals[label + "_errors"] += sum(
                (x ^ y).bit_count() for x, y in zip(guess, rest, strict=True)
            )
        totals["withheld"] += len(near) * len(rest)
    return dict(**batch.receipt(), senders=sources, scores=dict(totals))


def quartets(near, m):
    others = sorted(set(range(len(near))) - {m} - set(near[m]))
    two = [{c for _, c in reader.paths(near, a)} for a in range(len(near))]
    for a, b in permutations(near[m], 2):
        for x in sorted(two[b].intersection(others)):
            for y in sorted(two[a].intersection(two[x], others)):
                yield a, x, b, y


def terminal_plan(near):
    for m in MARKS:
        homes = sorted({h for q in quartets(near, m) for h in q})
        for a in homes:
            for immediate in False, True:
                for u in (0, 1 << m):
                    yield m, a, immediate, u


def first(log):
    v = bit(log[1].reply)
    return next((t for t, e in enumerate(log[1:-1]) if bit(e.reply) != v), None)


def positions():
    batch = Batch(1, 14564000)
    data = {}
    for m, a, immediate, u in terminal_plan(batch.near):
        books = batch.run(u, 1 << a, immediate)
        data[m, a, immediate, bool(u)] = [first(log) for log in books]
    totals = Counter()
    for m in MARKS:
        for a, x, b, y in quartets(batch.near, m):
            routes = [(a, b), (a, y), (x, b), (x, y)]
            for immediate, marked in (
                (True, False),
                (True, True),
                (False, False),
                (False, True),
            ):
                times = [data[m, i, immediate, marked][j] for i, j in routes]
                reverse = [data[m, j, immediate, marked][i] for i, j in routes]
                totals[str([int(immediate), int(marked), times, reverse])] += 1
    return dict(**batch.receipt(), scores=dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable consistency checks")
    results = {}
    for i in (0, 1):
        for fn in (ordinary, probes):
            key = fn.__name__ + str(i)
            results[key] = fn(i)
            print(key, results[key], flush=True)
    results["positions"] = positions()
    print(results["positions"])
    from . import cycle

    results["cycle"] = cycle.audit()
    print(results["cycle"])
    RECORD.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
