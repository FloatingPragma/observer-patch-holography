"""Check the two permutation tests and replay the clocks by scalar paid paths."""

from collections import defaultdict
from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORDERS = ("ABB", "BAB", "BBA")
BLOCK = "AB"*120
PAIRS = [2**i + 2**j for i in range(5) for j in range(i+1, 5)]


def targets():
    for a, b in run_path(str(HERE / "timing.py"))["actions"]():
        def apply(word, i):
            for c in word:
                i = (a if c == "A" else b)[i]
            return i

        for i in range(len(a)):
            assert apply(BLOCK, i) == i
            assert apply('AB', i) != apply('BA', i)
            assert len({apply(w, i) for w in ORDERS}) == 3
        # Possible endpoints after each number of As and Bs. Count the
        # smallest number of distinguishable answers over all starting rows.
        table = {(0, 0): [{i} for i in range(len(a))]}
        size = 7 if len(a) == 8 else 14
        for n in range(1, size+1):
            for x in range(n+1):
                y = n-x
                end = [set() for _ in a]
                for prev, move in (((x-1, y), a), ((x, y-1), b)):
                    for i, row in enumerate(table.get(prev, [])):
                        end[i].update(move[j] for j in row)
                table[x, y] = end
                if n < size:
                    assert max(map(len, end)) < len(a)
        assert min(map(len, table[size//2, (size+1)//2])) == len(a)


class Sphere:
    def __init__(self, level, rev, setup):
        self.sink = 40 * 4**level
        self.readers = [0, (11, 7)[level]]
        self.routes = {int(k): row[0] for k, row in setup.items()}
        self.initial = {int(k): arm for k, (_, arm, _) in setup.items()}
        self.tags = {int(k): tag for k, (_, _, tag) in setup.items()}
        self.hands = self.initial.copy()
        self.stock = {i: 4 for i in self.routes}
        self.rev = rev
        self.lane = 0
        self.credit = [0]*(self.sink+1)
        self.versions = [0]*(self.sink+1)
        self.grants = []
        self.pages = [[0]*10 for _ in self.credit]
        self.latest = [[0, 0] for _ in self.credit]
        self.direct = [0]*6
        self.first = [0]*4
        self.offered = [0]*10
        self.ack = [0]*10

    def receive(self, u, v, slot):
        self.words[v].append(8*self.tags[u] + 3 + slot)
        self.stock[v] += 1
        self.credit[v] += 1
        self.versions[v] += 1
        combined = self.tags[v] | self.tags[u]
        if combined != self.tags[v] and combined in PAIRS:
            self.pages[v][PAIRS.index(combined)] = (self.credit[v] << 32) + v + 1
        self.tags[v] = combined
        self.pages[v] = [x or y for x, y in zip(self.pages[v], self.pages[u])]
        self.latest[v] = list(map(max, self.latest[v], self.latest[u]))
        if v not in self.readers:
            return
        i = self.readers.index(v)
        j = 1-i
        self.latest[v][i] = self.credit[v]
        self.clock[i].append(self.latest[v][j])
        if u != self.readers[j]:
            return
        self.direct[j] = self.credit[u]
        self.direct[2+i] = self.direct[i]
        self.first[i] = 1+self.initial[u]
        self.first[2+i] = self.first[j]
        if self.credit[0] < 200 or (i == 0 and self.credit[0] == 200):
            self.direct[4+i] = self.direct[i]
        if i:
            self.offered = self.pages[u].copy()
        else:
            for k, stamp in enumerate(self.offered):
                if stamp and stamp == self.pages[v][k] and not self.ack[k]:
                    self.ack[k] = self.credit[v]

    def settle(self, donors):
        for u in donors:
            self.grants.append([u, self.versions[u], [1]])
            self.stock[u] += 1
        live = {u for u in self.routes if self.stock[u] > 1}
        while live:
            incoming = defaultdict(list)
            for u in sorted(live):
                if u % 2 != self.lane:
                    continue
                for _ in range(min(3, self.stock[u]-1)):
                    side = self.hands[u]
                    v = self.routes[u][side]
                    self.hands[u] = (side+1) % 3
                    self.stock[u] -= 1
                    self.versions[u] += 1
                    self.words[u].append(8*self.tags[u] + side)
                    if v != self.sink:
                        incoming[v].append(u)
            for v, senders in incoming.items():
                neighbours = sorted((i for i in self.routes[v] if i != self.sink),
                                    reverse=self.rev)
                for u in sorted(senders, reverse=self.rev):
                    self.receive(u, v, neighbours.index(u))
            self.lane ^= 1
            live = {u for u in live.union(incoming) if self.stock[u] > 1}
        # Two final idle visits leave the next service lane unchanged.

    def stage(self, word, record):
        self.words = defaultdict(bytearray)
        self.clock = [[], []]
        before = [self.credit[u] for u in self.readers]
        covered = None
        for n, c in enumerate(word, 1):
            self.settle({"A": [0], "B": self.readers[1:], "*": self.readers, ".": []}[c])
            if covered is None and all(self.latest[u][i] > before[i]
                                       for u in self.routes for i in (0, 1)):
                covered = n
        assert record == dict(
            books={str(u): w.hex() for u, w in self.words.items()},
            clock=self.clock, pages=self.pages, latest=self.latest, direct=self.direct,
            first=self.first, offered=self.offered, acknowledged=self.ack,
        )
        return covered


def audit(level, reverse, block, swaps):
    start = Sphere(level, reverse, block["setup"])
    start.stage(".", block["opening"])
    start.stage(BLOCK, block["prefix"])
    assert set(start.tags.values()) == {31}
    assert len({tuple(map(bool, start.pages[u])) for u in start.routes}) == 1
    assert start.credit[0] > 200 and min(start.direct[:4]) > 200
    prefixes = []
    cuts = []
    for order in ORDERS:
        bank = deepcopy(start)
        experiment = block[order]
        bank.stage(order, experiment["commands"])
        cuts.append((bank.stock.copy(), bank.hands.copy(), bank.credit.copy()))
        prefixes.append(tuple(tuple(code % 8 >= 3 for code in bank.words[u][:4])
                              for u in bank.readers))
        covered = bank.stage(BLOCK, experiment["suffix"])
        assert covered == experiment["covered"] == (5, 3)[level]
        bank.stage("***", experiment["probe"])
        assert list(map(len, bank.clock)) == [[11, 11], [12, 11]][level]
    assert cuts[0] == cuts[1] == cuts[2]
    assert len(set(prefixes)) == 3
    if level:
        assert all(len(set(column)) == 3 for column in zip(*prefixes))
    for key in ("suffix", "probe"):
        assert block["ABB"][key] == block["BAB"][key] == block["BBA"][key]
    check_swaps(start, level, swaps)
    print(level, reverse, "three command readings, one fresh reading", covered)


def path(bank, worker):
    hands = bank.hands.copy()
    route = []
    while worker != bank.sink:
        route.append(worker)
        assert len(route) < 1000
        k = hands[worker]
        hands[worker] = (k+1) % 3
        worker = bank.routes[worker][k]
    return route


def check_swaps(start, level, swaps):
    assert set(swaps) == {"", "AABB" if level == 0 else "A"+"B"*35}
    for prefix, cases in swaps.items():
        parent = deepcopy(start)
        if prefix:
            parent.stage(prefix, cases["before"])
        a, b = [path(parent, u) for u in parent.readers]
        common = set(a).intersection(b)
        if prefix:
            assert not common
            assert (len(a), len(b)) == ((20, 12), (20, 37))[level]
        else:
            assert len(common) == (9, 73)[level]
        for order in ("AB", "BA"):
            bank = deepcopy(parent)
            case = cases[order]
            for key, word in (("pair", order), ("after", "A"), ("probe", "***")):
                bank.stage(word, case[key])
                assert bank.lane == case[key+"_lane"]
                if key == "after" and prefix:
                    assert sum(byte % 8 < 3 for w in bank.words.values()
                               for byte in w) == (41, 597)[level]
            assert sorted(bank.grants) == case["funding"]
        left, right = cases["AB"], cases["BA"]
        if prefix:
            assert {k for k in left if left[k] != right[k]} == (set() if level else {"pair_lane"})
        else:
            assert left["pair"]["books"] != right["pair"]["books"]


def check():
    targets()
    data = json.loads(gzip.decompress((HERE / "order.json.gz").read_bytes()))
    swaps = json.loads(gzip.decompress((HERE / "swap.json.gz").read_bytes()))
    assert set(data) == set(swaps) == {"0/0", "0/1", "1/0", "1/1"}
    for label, block in data.items():
        level, rev = map(int, label.split("/"))
        audit(level, bool(rev), block, swaps[label])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
