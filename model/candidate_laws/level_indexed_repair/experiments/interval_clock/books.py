"""Reconstruct the causal past by matching directed contacts and receipt ordinals."""

from bisect import bisect_right
from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(key):
    data = json.loads(gzip.decompress((HERE / f"books-{key}.json.gz").read_bytes()))
    assert data["law"] == "level_indexed_repair/0.1"
    return data


class Books:
    def __init__(self, data):
        self.graph = {int(u): row[0] for u, row in data["books"].items()}
        self.raw = {int(u): row for u, row in data["books"].items()}
        self.words, self.receipts, self.incoming, self.outgoing = {}, {}, {}, {}
        self.dates = {}

    def read(self, u):
        if u in self.words:
            return
        near, priority, raw = self.raw[u]
        assert len(near) == len(priority) == 3
        assert sorted(v for v in priority if v >= 0) == sorted(v for v in near if v in self.graph)
        words = self.words[u] = bytes.fromhex(raw)
        receipts = self.receipts[u] = []
        incoming = self.incoming[u] = {}
        outgoing = self.outgoing[u] = defaultdict(list)
        count = Counter()
        previous = None
        for pos, byte in enumerate(words, 1):
            door = byte % 8
            if door < 3:
                assert previous is None or door == (previous+1) % 3
                previous = door
                outgoing[near[door]].append(pos)
            else:
                assert door < 6
                v = priority[door-3]
                assert v in self.graph and u in self.graph[v] and (u-v) % 2
                receipts.append(pos)
                incoming[pos] = v, count[v]
                count[v] += 1

    def position(self, u, credit):
        self.read(u)
        assert 1 <= credit <= len(self.receipts[u])
        return self.receipts[u][credit-1]

    def sender(self, u, pos):
        v, number = self.incoming[u][pos]
        self.read(v)
        sends = self.outgoing[v][u]
        assert number < len(sends), ("Missing prefix", u, pos, v, number)
        issue = sends[number]
        assert self.words[v][issue-1] // 8 == self.words[u][pos-1] // 8
        return v, issue

    def past(self, u, credit):
        """One inclusive cut per participant, closed under incoming tickets."""
        todo = deque([(u, self.position(u, credit))])
        ends = {}
        while todo:
            v, stop = todo.popleft()
            start = ends.get(v, 0)
            if stop <= start:
                continue
            ends[v] = stop
            for pos in self.receipts[v]:
                if start < pos <= stop:
                    todo.append(self.sender(v, pos))
                if pos > stop:
                    break
        return {v: bisect_right(self.receipts[v], stop) for v, stop in ends.items()}

    def stamp(self, source, u, credit):
        """Largest clock value at source causally below the given receipt."""
        if source == u or credit == 0:
            return credit
        key = source, u, credit
        if key not in self.dates:
            v, issue = self.sender(u, self.position(u, credit))
            prior = bisect_right(self.receipts[v], issue)
            self.dates[key] = max(self.stamp(source, u, credit-1), self.stamp(source, v, prior))
        return self.dates[key]

    def interval(self, start, left, finish, right):
        """Same-side events at every third receipt, endpoints included."""
        assert start % 2 == finish % 2 == 0
        counts = self.past(finish, 3*right)
        return {(u, k) for u, last in counts.items() if u % 2 == 0
                for k in range(1, last//3+1) if self.stamp(start, u, 3*k) >= 3*left}
