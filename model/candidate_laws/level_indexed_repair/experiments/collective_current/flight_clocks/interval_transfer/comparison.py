"""Pool ordinary tickets and compare possible intake dates with one station absent."""

from collections import defaultdict, Counter
from dataclasses import dataclass


@dataclass(frozen=True)
class Event:
    station: int
    position: int
    intake: int
    payload: int
    immediate: bool = False

    @property
    def mark(self):
        return self.station, self.intake


class Panel:
    """Identify both ends by (payer, door, ordinal). No visit numbers."""

    def __init__(self, early, tapes, sent=None):
        self.issues = {}
        self.receipts = {}
        self.following = defaultdict(list)
        self.counts = {}
        self.contacts = {}
        for name, hexdata in tapes.items():
            i = int(name)
            doors = early[name]["near"]
            seen = Counter()
            issued = [0] * 3 if sent is None else list(sent[name])
            q = rank = n = 0
            previous = None
            listening = False
            for pos, byte in enumerate(bytes.fromhex(hexdata), 1):
                op = byte % 8
                if op > 5:
                    raise ValueError(f"Invalid operation at {name}, word {pos}")
                if op >= 3:
                    if not listening:
                        q = rank = 0
                        n += 1
                    listening = True
                    q += 1
                    assert q <= 3
                    h = early[name]["priority"][op - 3]
                    side = early[str(h)]["near"].index(i)
                    seen[h] += 1
                    offset = 0 if sent is None else sent[str(h)][side]
                    key = h, side, offset + seen[h]
                    row = Event(i, pos, n, byte >> 3)
                    self.receipts[key] = row
                else:
                    listening = False
                    issued[op] += 1
                    key = i, op, issued[op]
                    rank += 1
                    # Initial calibration has no later grant. On the
                    # continuation admit only the q already funded sends.
                    limit = 3 if sent is None else q
                    row = Event(i, pos, n, byte >> 3, bool(n and rank <= limit))
                    self.issues[key] = row
                    self.contacts[key] = doors[op]
                if previous is not None:
                    self.following[previous].append(row)
                previous = row
            assert not listening
            self.counts[i] = n
        self.matches = {}
        for key, received in self.receipts.items():
            if key not in self.issues:
                # A cut can clip the other end in the early sample.
                assert sent is None or key[0] not in self.counts
                continue
            paid = self.issues[key]
            assert (
                self.contacts[key] == received.station
                and paid.payload == received.payload
            )
            self.following[paid].append(received)
            self.matches[key] = (paid, received)

    def before(self, first, last):
        """Strict precedence of two issues without any transfer durations."""
        todo = [self.issues[first]]
        seen = set()
        while todo:
            top = todo.pop()
            if top == self.issues[last]:
                return True
            if top not in seen:
                seen.add(top)
                todo.extend(self.following.get(top, ()))
        return False


def join(graph, source, target, delay):
    graph[source].append((target, delay))
    graph[target].append((source, -delay))


def connected(graph, source):
    stack = [source]
    dates = {source: 0}
    while stack:
        i = stack.pop()
        for j, d in graph.get(i, ()):
            value = dates[i] + d
            if j in dates:
                if dates[j] != value:
                    raise ValueError("Inconsistent closed path")
            else:
                dates[j] = value
                stack.append(j)
    return dates


def calibrate(early):
    """Recover directed offsets from the first three intakes, up to scale."""
    rows = Panel(early, {i: v["words"] for i, v in early.items()})
    comparisons = defaultdict(list)
    for x, y in rows.matches.values():
        if x.immediate:
            comparisons[x.station, y.station].append((x.intake, y.intake))

    # Each 1 -> 1, 2 -> 2 comparison equates the first two spans.
    same = defaultdict(list)
    for (i, j), pairs in comparisons.items():
        if (1, 1) in pairs and (2, 2) in pairs:
            join(same, i, j, 0)
    sites = connected(same, 0)
    time = {(i, n): n - 1 for i in sites for n in (1, 2)}
    offsets = {}
    while True:
        size = len(time) + len(offsets)
        for link, pairs in comparisons.items():
            i, j = link
            if i not in sites or j not in sites:
                continue
            for n, m in pairs:
                if (i, n) in time and (j, m) in time:
                    b = time[j, m] - time[i, n]
                    if offsets.setdefault(link, b) != b:
                        raise ValueError(f"Inconsistent directed difference at {link}")
                if link not in offsets:
                    continue
                if (i, n) in time:
                    time[j, m] = time[i, n] + offsets[link]
                elif (j, m) in time:
                    time[i, n] = time[j, m] - offsets[link]
        if len(time) + len(offsets) == size:
            break
    for (i, n), t in time.items():
        if n > 1:
            assert t > time[i, n - 1]

    # Rephase the local origins. Twice a duration minus the change
    # of phase must be one on every retained directed comparison.
    graph = defaultdict(list)
    for (i, j), b in offsets.items():
        if (j, i) in offsets:
            assert b + offsets[j, i] == 1
            graph[i].append((j, 2 * b - 1))
    phi = connected(graph, 0)
    admitted = {(i, j) for i in phi for j, d in graph[i]}
    return admitted, dict(
        connected=len(sites),
        fixed=len(time),
        directed=len(offsets),
        paired=len(admitted),
        stations=len(phi),
    )


@dataclass(frozen=True)
class Span:
    """Same component gives equality. Every finite bound otherwise is strict."""

    low: int | None
    high: int | None

    def sign(self):
        if self.low is not None and self.low == self.high:
            return (self.low > 0) - (self.low < 0)
        if self.low is not None and self.low >= 0:
            return 1
        if self.high is not None and self.high <= 0:
            return -1
        return None


class Comparison:
    def __init__(self, rows, admitted):
        edges = defaultdict(list)
        strict = [
            ((i, n), (i, n + 1)) for i, N in rows.counts.items() for n in range(1, N)
        ]
        for paid, received in rows.matches.values():
            if paid.immediate and (paid.station, received.station) in admitted:
                join(edges, paid.mark, received.mark, 1)
            elif paid.intake:
                strict.append((paid.mark, received.mark))

        # In a connected part the difference follows by adding
        # edge lengths with signs. Each part still has a free origin.
        self.time = {}
        self.group = {}
        count = 0
        for i, N in rows.counts.items():
            for n in range(1, N + 1):
                if (i, n) not in self.time:
                    component = connected(edges, (i, n))
                    self.time.update(component)
                    self.group.update(dict.fromkeys(component, count))
                    count += 1
        self.parts = count
        self.strict = {}
        self.bounded = {}
        for a, b in strict:
            self.impose(self.strict, a, b, 0)
            self.impose(self.bounded, a, b, 2 if a[0] == b[0] else 1)
        if not self.close(self.strict, strict=True):
            raise ValueError("Inconsistent intake order")

    def impose(self, graph, a, b, delay):
        i, j = self.group[a], self.group[b]
        minimum = delay + self.time[a] - self.time[b]
        graph[i, j] = max(graph.get((i, j), minimum), minimum)

    def close(self, graph, strict=False):
        # Longest walks give sharp lower bounds on the free origins.
        # All edges in a single problem are strict, or all are weak.
        for k in range(self.parts):
            for i in range(self.parts):
                if (i, k) not in graph:
                    continue
                for j in range(self.parts):
                    if (k, j) in graph:
                        d = graph[i, k] + graph[k, j]
                        graph[i, j] = max(graph.get((i, j), d), d)
            if (k, k) in graph and (graph[k, k] > 0 or strict and graph[k, k] == 0):
                return False
        return True

    def minimum(self, graph, a, b):
        u, v = self.group[a], self.group[b]
        diff = self.time[b] - self.time[a]
        if u == v:
            return diff
        if (u, v) in graph:
            return diff + graph[u, v]
        return None

    def interval(self, a, b):
        low = self.minimum(self.strict, a, b)
        back = self.minimum(self.strict, b, a)
        return Span(low, None if back is None else -back)
