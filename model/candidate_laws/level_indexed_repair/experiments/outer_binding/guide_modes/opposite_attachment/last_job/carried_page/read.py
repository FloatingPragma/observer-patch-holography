"""Reconstruct originals from both endpoints of signed tickets and local notebook order."""

from collections import Counter, defaultdict, deque
from copy import deepcopy
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
PAIR_BITS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
END = (547, 474, 409)


def load(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def decode(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def contacts(books, chart, sink):
    """Identify each exchange by payer, recipient and sequence number on that bond."""
    sends, receipts = Counter(), Counter()
    pending = Counter()
    outgoing = {}
    following = defaultdict(list)
    for u, tape in books.items():
        previous = None
        for w in tape:
            side = w & 7
            assert side < 6
            if side < 3:
                v = chart[u][0][side]
                sends[u, v] += 1
                key = (u, v, sends[u, v])
                outgoing[key] = w
            else:
                source = chart[u][1][side - 3]
                receipts[source, u] += 1
                key = (source, u, receipts[source, u])
            if previous is not None:
                following[previous].append(key)
                pending[key] += 1
            previous = key
    assert {k: v for k, v in sends.items() if k[1] != sink} == receipts
    for u, tape in books.items():
        count = Counter()
        for w in tape:
            slot = w & 7
            if slot >= 3:
                payer = chart[u][1][slot - 3]
                count[payer] += 1
                assert (w >> 3) == (outgoing[payer, u, count[payer]] >> 3)
    ready = deque(k for k in outgoing if not pending[k])
    done = 0
    while ready:
        k = ready.popleft()
        yield (*k[:2], outgoing[k])
        done += 1
        for child in following[k]:
            pending[child] -= 1
            if not pending[child]:
                ready.append(child)
    assert done == len(outgoing)


class Notebook:
    def __init__(self, chart, sink, stock, hands, labels):
        self.chart, self.sink = chart, sink
        self.stock = stock.copy()
        self.hand = defaultdict(int, hands)
        self.mask = defaultdict(int, labels)
        self.credit = Counter()
        self.page = defaultdict(lambda: [None] * 10)

    def compare(self, raw):
        for key, s in raw.items():
            u = int(key)
            assert (self.credit[u], self.mask[u], self.page[u]) == (
                s["credit"],
                s["mask"],
                s["pages"],
            )

    def replay(self, books):
        route = []
        for u, v, w in contacts(books, self.chart, self.sink):
            assert (
                self.stock[u] >= 2 and self.hand[u] == w & 7 and self.mask[u] == w >> 3
            )
            self.stock[u] -= 1
            self.stock[v] += 1
            self.hand[u] = (self.hand[u] + 1) % 3
            if v != self.sink:
                self.credit[v] += 1
                union = self.mask[u] | self.mask[v]
                if union != self.mask[v] and union in PAIR_BITS:
                    k = PAIR_BITS.index(union)
                    assert self.page[v][k] is None
                    self.page[v][k] = [v, self.credit[v]]
                self.mask[v] = union
                for i, item in enumerate(self.page[u]):
                    if self.page[v][i] is None:
                        self.page[v][i] = item
            route.append((u, v))
        return route


def verify():
    archive = load(HERE / "books.json.gz")
    chart = {int(u): v for u, v in archive["chart"].items()}
    reference = load(HERE.parent / "level202.json.gz")
    original = load(HERE.parent / "phase_source/tickets.json.gz")
    late = load(HERE.parents[1] / "late.json")["202"]
    guide = load(HERE.parents[2] / "level202.json.gz")
    hands = dict(zip(guide["sites"], late["hands"][:-1], strict=True))
    results = {417: [354, 1], 484: [417, 5], 1196: None}
    for u, c in original["chart"].items():
        if int(u) in chart:
            assert chart[int(u)] == c
    for dose, base_length in ((354, 82), (358, 60)):
        old = decode(original["cases"][str(dose)]["benches"]["untouched"]["books"])
        oldprep = decode(original["cases"][str(dose)]["preparation"])
        equal = {}
        for third in (417, 484, 1196, 2):
            d = archive["cases"][str(dose)][str(third)]
            labels = {u: 1 << i for i, u in enumerate((1091, 354, third, 0, 1))}
            stock = Counter(reference["residents"])
            stock[1091] += dose
            state = Notebook(chart, reference["sink"], stock, hands, labels)
            prep = decode(d["preparation"])
            assert {
                u: bytes(w & 7 for w in tape) for u, tape in prep.items()
            } == oldprep
            state.replay(prep)
            state.compare(d["opening"])
            assert all(u not in prep for u in END) and state.page[484][0] is None
            if third == 484:
                assert state.credit[417] == 3 and state.page[417][0] is None
            for mode in ("held", "replacement", "noRelay", "science"):
                trial = deepcopy(state)
                if mode != "noRelay":
                    trial.stock[547] += 1
                    trial.stock[474] += 1
                if mode == "replacement":
                    trial.stock[484] += 1
                books = decode(d[mode]["books"])
                route = trial.replay(books)
                trial.compare(d[mode]["readers"])
                if mode == "held":
                    assert not books
                    continue
                assert all(a[1] == b[0] for a, b in zip(route, route[1:]))
                if mode == "noRelay":
                    assert len(route) == base_length and route[-1] == (484, 547)
                    assert {u: bytes(w & 7 for w in t) for u, t in books.items()} == old
                    continue
                assert route[-3:] == [(484, 547), (547, 474), (474, 409)]
                assert all(w >> 3 == trial.mask[u] for u in END for w in books[u])
                assert [trial.credit[u] for u in END] == [1, 1, 1]
                if mode == "replacement":
                    assert len(route) == 3 and trial.stock[195] == 2
                    expected_mask = 5 if third in results else 1
                    assert all(
                        trial.mask[u] == expected_mask and trial.page[u][0] is None
                        for u in END
                    )
                else:
                    assert len(route) == base_length + 2 and route[0] == (195, 240)
                    if third in results:
                        assert all(
                            trial.mask[u] == 7 and trial.page[u][0] == results[third]
                            for u in END
                        )
                        equal[third] = [books[u] for u in END]
                    else:
                        assert all(
                            trial.mask[u] == 3 and trial.page[u][0] == [u, 1]
                            for u in END
                        )
            print(
                dose,
                third,
                "AB page at first receipt of 409",
                d["science"]["readers"]["409"]["pages"][0],
            )
        assert equal[417] == equal[484] == equal[1196]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
