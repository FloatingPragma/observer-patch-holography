"""Report phase from last issue doors and outward tickets on a matched tree."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "branches.py"))
PIN = "42f6703ecc4e43e41ebe84b1a61d0e3354e4e02a94655866c419cea0833e229c"


def rows():
    raw = (HERE / "interior.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    for original, row in zip(B["rows"](), json.loads(gzip.decompress(raw)), strict=True):
        assert original["digest"] == row["digest"]
        for key in ("words", "contacts"):
            assert not original[key].keys() & row[key].keys()
            original[key].update(row[key])
        yield original


def match(row, sites):
    """Match batches by both directed ordinals and the carried payload."""
    sent, calls = {}, []
    for u in sites | {527}:
        outgoing, incoming = Counter(), Counter()
        near, order = row["contacts"][str(u)]
        word = bytes.fromhex(row["words"][str(u)])
        intake = None
        for is_input, group in groupby(word, key=lambda x: x % 8 >= 3):
            block = list(group)
            if is_input:
                intake = {}
                for x in block:
                    v = order[x % 8-3]
                    assert v not in intake
                    intake[v] = (v, u, incoming[v], x >> 3)
                    incoming[v] += 1
            elif u == 527:
                assert intake is not None
                if len(block) == 3:
                    calls.append(intake)
            else:
                assert intake and len(block) <= len(intake)
                if len(block) != len(intake):
                    # Only a final truncated batch can be shorter.
                    assert sum(outgoing.values())+sum(incoming.values())+len(block) == len(word)
                    continue
                issued = {near[x % 8] for x in block}
                assert len(issued) == len(block)
                for x in block:
                    v = near[x % 8]
                    sent[u, v, outgoing[v], x >> 3] = (block[-1] % 8, issued, intake)
                    outgoing[v] += 1
    assert len(calls) >= 990
    return sent, calls[:990]


def tree(row, root, sites):
    near = {u: tuple(row["contacts"][str(u)][0]) for u in sites}
    parent = {root: 527}
    queue = [root]
    children = {}
    for u in queue:
        assert parent[u] in near[u]
        children[u] = (set(near[u]) & sites)-{parent[u]}
        for v in sorted(children[u]):
            assert v not in parent
            parent[v] = u
            queue.append(v)
    assert set(parent) == sites
    return near, children


def weights(children, target):
    """Solve (3I-A)x=e_target by eliminating the leaves first."""
    a, b = {}, {}
    for u in reversed(children):
        a[u] = F(1)/(3-sum(a[v] for v in children[u]))
        b[u] = a[u]*((u == target)+sum(b[v] for v in children[u]))
    root = next(iter(children))
    x = {root: b[root]}
    for u in children:
        for v in children[u]:
            x[v] = a[v]*x[u]+b[v]
    return x


def take(root, children, sent, call):
    """Ticket numbers only select the reports. Drop them before reading the phase."""
    report = {}
    pending = [(root, call)]
    while pending:
        u, intake = pending.pop()
        if u not in intake:
            return None
        last, issued, previous = sent[intake[u]]
        report[u] = last, issued & children[u]
        pending.extend((v, previous) for v in children[u])
    return report


def phase(near, x, report, complete):
    value = F(0)
    for u, (last, outward) in report.items():
        value += sum(x[u]-x.get(v, 0) for v in near[u][:last+1])
        if complete:
            value += sum(x[v] for v in outward)
    return value % 1


def devices(row):
    arms = {520: {273, 520, 609, 560, 567}, 524: {275, 524, 537, 542, 541}}
    if not row["straight"]:
        arms[524].update((514, 516))
    return arms


def reports(row):
    arms = devices(row)
    sent, calls = match(row, arms[520] | arms[524])
    read, rates = {}, []
    for root, first in ((520, 273), (524, 275)):
        near, children = tree(row, root, arms[root])
        probes = [weights(children, j) for j in (first, root)]
        rates.extend(x[first] for x in probes)
        assert tuple(rates[-2:]) == B["rates"](5, root == 524 and not row["straight"])
        read[root] = {}
        for i, call in enumerate(calls, 1):
            report = take(root, children, sent, call)
            if report is not None:
                read[root][i] = tuple(phase(near, x, report, full)
                                      for full in (True, False) for x in probes)
    return read, rates


def check(read, rates):
    both = read[520].keys() & read[524].keys()
    start = min(t for t in both if 100 <= t <= 440)
    availability = Counter((i in read[520], i in read[524]) for i in range(1, 991))
    misses, bare, checked = 0, 0, 0
    for r, book in enumerate(read.values()):
        for t, values in book.items():
            if t == start or t > 940:
                continue
            for j, (a, b) in enumerate(zip(book[start], values)):
                wrong = (a-b-(t-start)*rates[2*r+j % 2]) % 1 != 0
                if j < 2:
                    checked += 1
                    misses += wrong
                else:
                    bare += wrong
    lookup = {}
    for h in range(1, 941):
        lookup.setdefault(tuple(h*f % 1 for f in rates), h)
    guesses = {}
    for t in sorted(both):
        if 440 < t <= 940:
            key = tuple((book[start][j]-book[t][j]) % 1 for book in read.values() for j in (0, 1))
            guesses[t-start] = lookup.get(key)
    return tuple(availability[a, b] for a, b in ((1, 1), (1, 0), (0, 1), (0, 0))), (
        start, checked, misses, bare, len(guesses), sum(h != g for h, g in guesses.items()))


def decode(anchor, snapshots, rates, lookup):
    """The latest successful snapshot on each arm can come from a different call."""
    key = []
    for initial, history, rate in zip(anchor, snapshots, rates):
        for age, item in enumerate(history):
            if item is not None:
                key.append((initial-item+age*rate) % 1)
                break
        else:
            return None
    return lookup.get(tuple(key))


def short_clock(read, rates, length=4):
    """Retrospective four-call reader using only the two first-site charges."""
    anchor = [book[103][0] for book in read.values()]
    rates = rates[::2]
    lookup = {}
    for h in range(1, 941):
        lookup.setdefault(tuple(h*f % 1 for f in rates), h)
    scores = Counter()
    for t in range(441, 941):
        windows = [[book[t-j][0] if t-j in book else None for j in range(length)]
                   for book in read.values()]
        guess = decode(anchor, windows, rates, lookup)
        scores["refused" if guess is None else "correct" if guess == t-103 else "wrong"] += 1
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in rows():
        data = reports(row)
        print(row["straight"], row["reverse"], check(*data), short_clock(*data),
              short_clock(*data, 3))
