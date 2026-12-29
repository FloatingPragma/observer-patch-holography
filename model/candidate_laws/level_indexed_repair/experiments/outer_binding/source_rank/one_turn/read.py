"""Audit every paid ticket and compare deposit vectors using only the saved books."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Ledger:
    def __init__(self, trial):
        self.chart = trial
        self.hand = trial["initialHands"].copy()
        self.stock = trial["openingStock"].copy()
        self.terminals = trial["gates"] + [trial["sink"]]

    def phase(self, raw, grants):
        paid = defaultdict(list)
        accepted = defaultdict(list)
        sink = self.chart["sink"]
        before = self.deposits()
        for site, dose in grants.items():
            self.stock[site] += dose
        for key, words in raw.items():
            u = int(key)
            assert 0 <= u < sink
            for word in bytes.fromhex(words):
                port = word & 7
                assert port < 6
                if port < 3:
                    assert (
                        u not in self.terminals
                        and self.stock[u] > 1
                        and self.hand[u] == port
                    )
                    v = self.chart["neighbours"][u][port]
                    self.hand[u] = (port + 1) % 3
                    self.stock[u] -= 1
                    if v == sink:
                        self.stock[sink] += 1
                    else:
                        paid[u, v].append(word >> 3)
                else:
                    v = self.chart["receivers"][u][port - 3]
                    assert v >= 0
                    self.stock[u] += 1
                    accepted[v, u].append(word >> 3)
        assert dict(paid) == dict(accepted)
        assert all(
            n in (0, 1) for u, n in enumerate(self.stock) if u not in self.terminals
        )
        return [a - b for a, b in zip(self.deposits(), before)]

    def deposits(self):
        return [self.stock[u] for u in self.terminals]


def direction_rank(patterns, terminals):
    # Each nonzero column is a directed edge between two detectors. A spanning
    # forest is a basis over the reals for its incidence columns.
    component = {u: u for u in terminals}
    rank = 0
    for removed, added in patterns:
        before, after = component[removed], component[added]
        if before != after:
            component = {u: after if c == before else c for u, c in component.items()}
            rank += 1
    return rank


def audit(series):
    edits, targets, doses = (series[key] for key in ["edits", "targets", "doses"])
    assert targets == [
        series["neighbours"][s][series["initialHands"][s]] for s in edits
    ]
    n = len(edits)
    patterns, moves = set(), Counter()
    witness = None
    for trial in series["trials"]:
        books = [Ledger(series) for _ in range(2)]
        terminals = books[0].terminals
        arms = trial["arms"]
        for book, arm, setup in zip(books, arms, [targets, edits]):
            book.phase(arm["setup"], Counter(setup))
        assert books[0].stock == books[1].stock
        for u, rows in enumerate(series["receivers"]):
            if any(peer >= 0 for peer in rows):
                assert books[0].stock[u] == 1
        assert all(
            books[1].hand[u] == (old + (u in edits)) % 3
            for u, old in enumerate(books[0].hand)
        )
        paid = 0
        for i, dose in enumerate(doses):
            for book, arm in zip(books, arms):
                delta = book.phase(arm["cuts"][i], {trial["donor"]: dose - paid})
                assert min(delta) >= 0 and sum(delta) == dose - paid
            paid = dose
            delta = [a - b for a, b in zip(books[1].deposits(), books[0].deposits())]
            assert sum(delta) == 0
            moved = sum(max(0, x) for x in delta)
            moves[moved] += 1
            assert moved <= n
            if moved == 1:
                patterns.add((terminals[delta.index(-1)], terminals[delta.index(1)]))
            if moved == n and witness is None:
                witness = dict(
                    dose=dose,
                    donor=trial["donor"],
                    difference={str(u): v for u, v in zip(terminals, delta) if v},
                )
        held_example = series["seed"] == 2713 and trial["donor"] == 0
        if held_example:
            assert [books[i].stock[u] - 1 for i in (0, 1) for u in (7, 31)] == [
                86,
                85,
                85,
                86,
            ]
        for j, (book, arm, correct) in enumerate(zip(books, arms, [edits, targets])):
            extra = book.phase(arm["correction"], Counter(correct))
            assert sum(extra) == n
            if held_example:
                assert terminals[extra.index(1)] == (31, 7)[j]
        assert books[0].stock == books[1].stock and books[0].hand == books[1].hand
        for book, arm in zip(books, arms):
            probe = book.phase(arm["fresh"], {trial["fresh"]: 1})
            assert sum(probe) == 1
            if held_example:
                assert trial["fresh"] == 3 and terminals[probe.index(1)] == 9

        def contact_books(arm):
            return {
                u: [word & 7 for word in bytes.fromhex(data)]
                for u, data in arm["fresh"].items()
            }

        assert contact_books(arms[0]) == contact_books(arms[1])
    return dict(
        seed=series["seed"],
        edits=edits,
        comparisons=moves.total(),
        counts=dict(sorted(moves.items())),
        trials=len(series["trials"]),
        rank=direction_rank(patterns, terminals),
        witness=witness,
    )


def run():
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [r["seed"] for r in records] == [1879, 1901, 2713, 1901]
    for r in records[:3]:
        assert r["edits"] == [0] and r["doses"] == [*range(1, 65), 1024]
        seen = {0}
        front = {0}
        for _ in range(3):
            front = {v for u in front for v in r["neighbours"][u]} - seen - {r["sink"]}
            seen.update(front)
        assert set(r["gates"]) == front and len(front) == 12
        assert {t["donor"] for t in r["trials"]} == seen - front and len(
            seen - front
        ) == 10
    out = [audit(r) for r in records]
    assert all(r["rank"] == 11 for r in out[:2])
    assert out[-1]["edits"] == [0, 5] and out[-1]["counts"] == {2: 1}
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the books.")
    print(json.dumps(run(), indent=2))
