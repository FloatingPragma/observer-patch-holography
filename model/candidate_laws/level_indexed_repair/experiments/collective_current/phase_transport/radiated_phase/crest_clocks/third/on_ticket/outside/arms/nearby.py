"""First-copy predictions from unmarked local books. No service dates or payloads."""

from bisect import bisect_right
from collections import Counter, defaultdict, deque
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "beat_forecast.py"))
F, P, R = LAB["F"], LAB["P"], LAB["R"]
WAITS = ("prompt", "pilot", "period", "third", "fourth")


def neighbourhood(row, depth):
    sites = {F, R}
    for _ in range(depth):
        sites.update({v for u in sites for v in row["books"][str(u)][0] if v is not None})
    return {u: LAB["book"](row, u) for u in sorted(sites)}


class Copies:
    def __init__(self, panel):
        self.panel = panel
        self.incoming, self.slot = {}, {}
        self.outgoing = defaultdict(list)
        self.writes = []
        self.pilot = []
        for u, (near, order, word) in panel.items():
            counts = Counter()
            credit = intake = 0
            seen = set()
            for j, op in enumerate(word, 1):
                assert op < 6
                counts[op] += 1
                if op < 3:
                    seen.clear()
                    self.outgoing[u, near[op]].append(j)
                    continue
                credit += 1
                intake += int(not seen)
                v = order[op - 3]
                seen.add(v)
                self.incoming[v, u, counts[op]] = j
                self.slot[u, j] = (v, counts[op], intake, credit)
                if u == F and len(seen) == 3 and counts[order.index(P) + 3] >= 8:
                    self.writes.append(j)
                if u == R and v == 62741:
                    self.pilot.append(j)
        assert len(self.writes) >= 2

    def first(self, author, entry):
        # A first receipt suffices. Later copies cannot enable an earlier issue.
        earliest = {author: entry}
        path = {author: [author]}
        queue = deque([author])
        while queue:
            u = queue.popleft()
            for v in self.panel[u][0]:
                if v not in self.panel:
                    continue
                issues = self.outgoing[u, v]
                pos = bisect_right(issues, earliest[u])
                if pos == len(issues):
                    continue
                j = self.incoming[u, v, pos + 1]
                if v not in earliest or j < earliest[v]:
                    earliest[v] = j
                    path[v] = path[u] + [v]
                    queue.append(v)
        return earliest, path

    def ticket(self, u, j):
        v, n, _, _ = self.slot[u, j]
        return v, u, n

    def prediction(self, paths, radius):
        events = {}
        for i, write in enumerate(self.writes[:2]):
            request, via = self.first(F, write)
            arrived = request[R]
            # R gets a direct copy on the immediate issue, so no earlier
            # route to the writer can exist, even in a smaller panel.
            assert via[R] == [F, R]
            assert paths.length(self.ticket(F, write), self.ticket(R, arrived)) == 1
            first = bisect_right(self.pilot, arrived)
            for wait, answer in enumerate([arrived, *self.pilot[first:first+4]]):
                reply, route = self.first(R, answer)
                deliveries = []
                for origin, entry, dest, trail, readers in (
                    (F, write, request, via, (63206, 62725)),
                    (R, answer, reply, route, (F, 63206, 62725)),
                ):
                    for u in readers:
                        j = dest[u]
                        v, _, intake, credit = self.slot[u, j]
                        span = paths.length(self.ticket(origin, entry), self.ticket(u, j))
                        proved = span is not None and 0 < span <= radius
                        if span is not None:
                            assert span >= len(trail[u]) - 1
                        deliveries.append((u, j, v, intake, credit, span, proved, trail[u]))
                events[f"{WAITS[wait]}/{i}"] = write, answer, deliveries
        assert len(events) == 10
        return events


def forecast(row, radius=9):
    panel = neighbourhood(row, radius)
    # Exclude launch stations from the immediate-passage witness. They still
    # participate in ordinary causal transmission in the full neighbourhood.
    timing = {u: b for u, b in panel.items() if u not in row["launches"]}
    return Copies(panel).prediction(LAB["Paths"](timing), radius)


def load():
    return json.loads(lzma.decompress((HERE / "near.json.xz").read_bytes()))


def digest(predictions):
    return sha256(json.dumps(predictions, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


COMMITMENT = "1f6e4d3d43afbb863b15aace9cfebcb7cd9915c8c7f500a9af7fa052cb13ec4d"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    value = digest({k: forecast(row) for k, row in load().items()})
    assert value == COMMITMENT
    print(value)
