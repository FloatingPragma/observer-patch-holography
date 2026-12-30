"""Match the paid words and reconstruct the packets without the service kernel."""

from collections import defaultdict, deque
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
capture = run_path(str(HERE / "capture.py"))
BLOCK, WORDS, ASK = (capture[k] for k in ("BLOCK", "WORDS", "ASK"))
sys.path.insert(0, str(HERE.parents[3]))
try:
    from opening import prepare
finally:
    sys.path.pop(0)


class Books:
    """Process payments in any order respecting both originals and local books."""

    def __init__(self, a):
        self.workers = [u for u in range(a.sink) if a.active[u]]
        self.near = a.near.tolist()
        self.slots = a.priority.tolist()
        self.bea = a.bea
        self.sink = a.sink
        self.units = a.stock.tolist()
        self.hand = a.hand.tolist()
        self.labels = a.mask.tolist()
        self.credit = [0] * a.sink
        self.sent = [0] * a.sink
        self.known = [(0, 0)] * a.sink
        self.pages = [dict() for _ in range(a.sink)]
        self.direct = []
        self.arrivals = []
        self.peer = [0, 0]
        self.front = [[], []]

    def read(self, section, grant=None, *, report=False):
        if grant is not None:
            self.units[self.near[0]["AB".index(grant)]] += 3
        entries = {u: deque(bytes.fromhex(b)) for u, b in zip(self.workers, section, strict=True)}
        todo = deque(u for u, words in entries.items() if words)
        mail = defaultdict(deque)
        received = defaultdict(list)
        while todo:
            u = todo.popleft()
            row = entries[u]
            while row:
                code, payload = row[0] & 7, row[0] >> 3
                if code < 3:
                    assert self.hand[u] == code and self.units[u] > 1
                    assert self.labels[u] == payload
                    self.units[u] -= 1
                    self.hand[u] = (code + 1) % 3
                    self.sent[u] += 1
                    v = self.near[u][code]
                    if u == 0 and v == self.bea:
                        self.direct.append(0)
                    if v != self.sink:
                        # Pages are immutable once filled. Copy the slots at issue.
                        mail[u, v].append((payload, self.known[u], tuple(self.pages[u].items())))
                        todo.append(v)
                else:
                    assert code < 6
                    payer = self.slots[u][code-3]
                    assert payer >= 0
                    if not mail[payer, u]:
                        break
                    mask, dates, pages = mail[payer, u].popleft()
                    assert mask == payload
                    self.credit[u] += 1
                    self.units[u] += 1
                    if u == 0:
                        self.arrivals.append(payer)
                        if payer == self.bea:
                            self.direct.append(1)
                    echo = None
                    if (payer, u) in ((0, self.bea), (self.bea, 0)):
                        side = int(u == self.bea)
                        echo = self.peer[side]
                        self.peer[1-side] = dates[1-side]
                    if report:
                        received[u].append((payer, self.credit[u], dates, mask, pages, echo))
                    joined = mask | self.labels[u]
                    if joined != self.labels[u] and joined.bit_count() == 2:
                        assert joined not in self.pages[u]
                        self.pages[u][joined] = (u, self.credit[u])
                    self.labels[u] = joined
                    for k, page in pages:
                        self.pages[u].setdefault(k, page)
                    old = self.known[u]
                    stamps = [max(old[0], dates[0]), max(old[1], dates[1])]
                    if u in (0, self.bea):
                        side = int(u == self.bea)
                        stamps[side] = self.credit[u]
                        self.front[side].append(stamps[1-side])
                    self.known[u] = tuple(stamps)
                row.popleft()
        assert not any(entries.values()) and not any(mail.values())
        assert all(self.units[u] == 1 for u in self.workers)
        return dict(received)

    def ready(self):
        return (self.credit[0] >= 200 and all(self.sent[u] for u in self.workers)
                and all(self.labels[u] == self.labels[v]
                        and self.pages[u].keys() == self.pages[v].keys()
                        for u in self.workers for v in self.near[u] if v != self.sink))

    def caught_up(self, mark):
        return all(all(x >= y for x, y in zip(self.known[u], mark, strict=True))
                   for u in self.workers)


def trips(issued):
    n = 0
    for side in issued:
        if side == n % 2:
            n += 1
    return n // 2


def opening(a, warm):
    ledger = Books(a)
    ledger.read(warm[0])
    start = done = None
    for i, section in enumerate(warm[1:], 1):
        ledger.read(section, BLOCK[(i-1) % 4])
        if i % 4:
            continue
        if start is None and ledger.ready():
            start = len(ledger.direct)
        elif start is not None and done is None and trips(ledger.direct[start:]):
            done = i
    assert done is not None and len(warm) == done + 5
    return ledger


def question(ledger, text, rows):
    """Compare even the dates on incoming packets before taking maxima."""
    reader = deepcopy(ledger)
    credits = reader.credit[0], reader.credit[reader.bea]
    payments = [reader.read(row, letter, report=True)
                for letter, row in zip(text, rows, strict=True)]
    return (rows, payments, [f[n:] for f, n in zip(reader.front, credits, strict=True)])


def distinct(rows):
    results = []
    for row in rows:
        if row not in results:
            results.append(row)
    return len(results)


def inspect(trial, warm, arms, digests):
    level, seed, priority = trial
    assert tuple(arms) == WORDS and len(digests) == 26
    assert all(len(bytes.fromhex(d)) == 32 for d in digests)
    a = prepare(level, seed=seed, reverse_priority=priority)
    base = opening(a, warm)
    mark = base.credit[0]
    warm_count = (len(warm)-1)//4
    before, after, answers = [], [], []
    dates, books, readings = {}, {}, {}
    same = None
    for word, (message, continuation, queries) in arms.items():
        here = deepcopy(base)
        for i, (letter, row) in enumerate(zip(word, message, strict=True)):
            if i == 3 and word in (WORDS[0], WORDS[-1]):
                dates[here.arrivals[mark]] = here.credit[0]
            here.read(row, letter)
        books[word] = here.arrivals
        stamp = here.credit[0], here.credit[a.bea]
        assert len(queries) == 4 and len(continuation) % 4 == 0
        early = [question(here, q, rows) for q, rows in zip(ASK, queries[:2], strict=True)]
        before.append(early)
        start = len(here.direct)
        wait = len(continuation)//4
        for i, row in enumerate(continuation, 1):
            here.read(row, BLOCK[(i-1) % 4])
            if i % 4 == 0:
                done = trips(here.direct[start:]) >= 2 and here.caught_up(stamp)
                assert done == (i == len(continuation))
        assert 1 <= wait <= capture["LIMIT"]
        counts = stamp, wait, here.credit[0], here.credit[a.bea]
        if same is None:
            same = counts
        assert same == counts
        after.append([question(here, q, rows) for q, rows in zip(ASK, queries[2:], strict=True)])
        answers.append((here.hand, here.credit, here.sent, here.labels, here.pages, here.known, here.peer))
    assert distinct(answers) == distinct(after) == 1
    assert set(dates) == set(base.near[0][:2])
    for word, arrivals in books.items():
        first = arrivals[mark]
        pair = first, arrivals[dates[first]]
        readings[word] = "".join("AB"[base.near[0].index(u)] for u in pair)
        assert readings[word] == word[0] + word[3]
    assert len(set(readings.values())) == 4
    return dict(preparation=warm_count, first=mark+1, fourth=[dates[u]+1 for u in base.near[0][:2]],
                dates=list(stamp), blocks=wait, askAt=list(counts[2:]),
                earlyWords=distinct([[t[0] for t in entry] for entry in before]),
                earlyPackets=distinct([[t[1] for t in entry] for entry in before]),
                earlyFronts=distinct([[t[2] for t in entry] for entry in before]),
                firstDate=[reply[0][2][0][0] for reply in before],
                late=distinct(after))


def reports(raw):
    for row, trial in zip(json.loads(raw), capture["TRIALS"], strict=True):
        assert tuple(row[0]) == trial
        yield trial, inspect(*row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    raw = gzip.decompress(capture["ARCHIVE"].read_bytes())
    print(sha256(raw).hexdigest())
    for trial, result in reports(raw):
        print(trial, result)
