"""Reconstruct local fronts from paired payments. No order of service is read."""

from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "read.py"))


class Paths:
    def __init__(self, base, groups=4):
        self.panel = base["panel"]
        self.origins = self.panel+base["beacons"]
        self.index = {u: 1 << i for i, u in enumerate(self.origins)}
        self.sends = defaultdict(list)
        self.receipts = defaultdict(list)
        self.ask, self.close, self.raw = {}, {}, {}
        for name, (near, order, words) in base["books"].items():
            u, count = int(name), Counter()
            self.raw[u] = bytes.fromhex(words)
            for i, byte in enumerate(self.raw[u], 1):
                slot = byte % 8
                if slot < 3:
                    self.sends[u, near[slot]].append(i)
                else:
                    assert slot < 6
                    payer = order[slot-3]
                    self.ask[u, i] = payer, count[payer]
                    count[payer] += 1
                    self.receipts[u].append(i)
                    n = len(self.receipts[u])
                    if u in self.panel and n % 3 == 0 and n <= 3*groups:
                        self.close[u, i] = self.index[u] << (n//3*len(self.origins))

        @lru_cache(None)
        def after(u, i):
            if not i:
                return self.index.get(u, 0)
            return after(u, i-1) | self.close.get((u, i), 0) | self.carried(u, i)
        self.after = after

    def carried(self, u, i):
        if (u, i) not in self.ask:
            return self.after(u, i-1)
        v, k = self.ask[u, i]
        j = self.sends[v, u][k]
        assert self.raw[v][j-1] >> 3 == self.raw[u][i-1] >> 3
        return self.after(v, j-1)

    def verify(self, data):
        """Check every observed bit through eight full groups or the saved end."""
        roster = self.origins+data.get("opposite", [])
        mask = (1 << len(self.origins))-1
        tables = {}
        for u in roster:
            limit = (self.receipts[u][23] if len(self.receipts[u]) >= 24
                     else len(self.raw[u]))
            tokens = [self.carried(u, i) & mask for i in range(1, limit+1)]
            tables[u] = [(w % 8, tag) for w, tag in zip(self.raw[u], tokens)]
        for probes, _, words, _ in data["trials"]:
            assert len(roster) == len(words)
            flags = [self.index[t] for t in data["beacons"]+probes]
            for u, raw in zip(roster, words):
                cut = min(len(tables[u]), len(raw)//2)
                actual = bytes.fromhex(raw)
                assert cut == min(len(tables[u]), 72)
                for byte, (slot, tag) in zip(actual, tables[u][:cut]):
                    assert byte % 8 == slot
                    assert byte >> 3 == sum(1 << i for i, f in enumerate(flags) if f & tag)

    def delays(self, start):
        """First group with a paid path from each source's specified close."""
        first = {}
        for v in self.panel:
            stops = [(n, self.after(v, pos)) for n, pos in
                     enumerate(self.receipts[v][2:36:3], 1)]
            for u in self.panel:
                bit = self.index[u] << (start*len(self.origins))
                first[u, v] = next((j-start for j, past in stops if bit & past), None)
        return first


def count_intervals(matrix, centre):
    result = []
    for span in range(1, 5):
        result.append(sum(t >= matrix[centre][p] and span-t >= row[centre]
                          for p, row in matrix.items() for t in range(span+1)))
    return result


def check(key, blind=False):
    data = R["load"](key)
    path = Paths(data)
    path.verify(data)
    if blind:
        with gzip.open(HERE / f"blind-{key}.json.gz") as f:
            path.verify(json.load(f))
    _, observed = R["check"](key)
    stats = Counter()
    for start in range(1, 5):
        lag = path.delays(start)
        for (u, v), (s, t) in product(observed, repeat=2):
            a, b = lag[u, s], lag[v, t]
            if a is None or b is None:
                stats["missing"] += 1
            elif max(a, b) == observed[u, v][s, t]:
                stats["agree"] += 1
            else:
                stats["different"] += 1
    if key != "thin":
        assert stats == {"agree": 22500}
        o = data["origin"]
        assert count_intervals(observed, (o, o)) == [2, 19, 36, 111]
    path.after.cache_clear()
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in R["CASES"]:
        print(case, check(case, case in ("3", "202", "thin")))
