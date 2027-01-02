"""Join the two signed ends of each payment and carry the two reports."""

from collections import defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PEER = run_path(str(HERE.parent / "peer.py"))
W, C = PEER["W"], PEER["ABC"][2]
READER = PEER["OLD"]["R"]
load = PEER["load"]
SINGLES = tuple(range(1, 34))
TRIALS = (("single", SINGLES), ("three", (13, 22, 33)), ("together", (33,)))


def interval(stops):
    return pairwise((0, *stops))


def join(books, ports):
    """Match FIFO records. A receipt refers to its issue by complemented index."""
    todo = {u: deque(bytes.fromhex(t)) for u, t in books}
    assert len(books) == len(todo) and all(todo.values())
    sent = defaultdict(deque)
    events = []
    while True:
        before = len(events)
        for u, words in todo.items():
            while words:
                d = words[0]
                assert d < 6
                v = ports[u][d]
                assert v >= 0
                if d >= 3:
                    if not sent[v, u]:
                        break
                    events.append((~sent[v, u].popleft(), u))
                else:
                    sent[u, v].append(len(events))
                    events.append((u, v))
                words.popleft()
        if len(events) == before:
            break
    assert not any(todo.values()) and not any(sent.values())
    return events


def carry(events, previous, peer, reader):
    """One credit component. Issues convey the value at issue time."""
    state = bytearray(previous)
    messages = bytearray(len(events))
    front = bytearray()
    for j, (a, b) in enumerate(events):
        if a >= 0:
            messages[j] = state[a]
        else:
            if b == peer:
                assert messages[~a] <= state[b]
                state[b] += 1
            elif messages[~a] > state[b]:
                state[b] = messages[~a]
            if b == reader:
                front.append(state[b])
    return bytes(state), bytes(front)


class Panel:
    def __init__(self):
        raw = decompress((HERE / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == (
            "77827ae8ee5d51f1c3e16fc40682b3027a09ae05103dfe1534eb3c2eac074d62")
        self.runs = load(HERE / "books.json.gz")
        self.source = load(HERE.parents[2] / "books.json.gz")
        self.roster = PEER["extended"]()["roster"]
        self.names = sorted(map(int, self.roster))
        self.index = {u: j for j, u in enumerate(self.names)}
        self.w, self.c = self.index[W], self.index[C]
        self.ports = [[self.index.get(v, -1) for v in x["doors"] + x["incoming"]]
                      for x in (self.roster[str(u)] for u in self.names)]
        self.bills = {k: READER["price"](r["adaptive"], self.source["roster"])
                      for k, r in self.source["cases"].items()}
        assert len(self.runs) == 15 and self.runs.keys() == self.bills.keys()

    def opening(self, key):
        events = []
        for phase in ("formation", "pulse"):
            raw = self.source["cases"][key][phase]
            events.append(join([(self.index[int(u)], t) for u, t in raw.items()], self.ports))
        return events

    def batch(self, key, i, j):
        return self.runs[key]["edges"][i][j-i-1]

    def word(self, key, i, j):
        return bytes.fromhex(dict(self.batch(key, i, j)).get(self.w, ""))

    def predict(self, key, stops):
        events = [*self.opening(key)]
        events.extend(join(self.batch(key, i, j), self.ports) for i, j in interval(stops))
        marks = []
        for peer, reader in ((self.c, self.w), (self.w, self.c)):
            state = bytes(len(self.names))
            front = []
            for part in events:
                state, obs = carry(part, state, peer, reader)
                front.extend(obs)
            marks.append(front)
        return marks

    def check_run(self, key, stops, record):
        assert self.predict(key, stops) == record["marks"]
        tape = b""
        for (i, j), seal in zip(interval(stops), record["closes"], strict=True):
            tape += self.word(key, i, j)
            assert tape == READER["measured"](seal, W, self.roster)
        assert len(record["marks"][0]) == sum(d >= 3 for d in tape)
        return tape
