"""Passive reading at 8 and 3, unmodified opening 1486. Run next to click/scan/."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

LIST = Path(__file__).resolve().parents[2]
EV = run_path(str(LIST / "stationary.py"))
OLD = run_path(str(LIST / "check.py"))
CLICK = run_path(str(LIST / "click" / "check.py"))
BLOCKS = run_path(str(LIST / "click" / "peer.py"))["blocks"]
P = EV["PORTS"]
ROW = OLD["setup"](False)
_, offsets = EV["READ"]["normalize"](ROW)
START = (
    tuple((x - y) % 3 for x, y in zip(ROW["first"][1:], offsets[1:], strict=True))
    + (0, 0, 0),
    0,
)
FIRST = frozenset([START])


@cache
def dial(k):
    h = (0, 29, 36, 39, 1, 4, 11, 0)
    return (CLICK["account"](k[0], h, 40, P) + 11) % 40


@cache
def edges(key):
    s, count = key
    # Use one receipt from 19 at 8 as the mark. The two arms contribute at most one each.
    left, right = (
        int(any(P[i][(s[i - 1] + j) % 3] == 1 for j in range(s[k])))
        for i, k in ((2, 6), (6, 8))
    )
    contact = any(P[1][(s[0] + j) % 3] == 6 for j in range(1 + left + right))
    replies = []
    for grant in (0, 1):
        t = EV["step"](s, grant)[0]
        extra = t[8] - int(contact)
        assert extra in (0, 1)
        target = t, (0 if contact else count + extra)
        assert dial(target) == (dial(key) + 29 + grant) % 40
        label = (2 * left + right, count if contact else -1, extra if contact else -1)
        replies.append((label, target))
    return tuple(replies)


def record(b8, b3, row):
    # Join successive receipts from 8 by ordinal. No presumed simultaneity of different intakes.
    unit = 3 + row["incoming"][6].index(8)
    other = 3 + row["incoming"][6].index(10)
    logs = []
    count = 0
    for inc, items in BLOCKS(b3):
        if inc:
            if unit in items:
                logs.append((count, int(other in items)))
                count = 0
            else:
                assert items == (other,)
                count += 1
    pay3 = row["doors"][1].index(3)
    sponsor, left, right = [3 + row["incoming"][1].index(v) for v in (19, 21, 3)]
    lines = iter(BLOCKS(b8))
    m = 0
    result = []
    stop = 0
    for inc, items in lines:
        assert inc and items.count(sponsor) == 1
        pair = 2 * int(left in items) + int(right in items)
        out, paid = next(lines)
        assert not out and len(paid) == len(items)
        extra = (-1, -1)
        if pay3 in paid:
            extra = logs[m]
            m += 1
            stop = len(result) + 1
        result.append((pair, *extra))
    assert m == len(logs)
    return result[:stop]


@cache
def forward(states):
    g = defaultdict(set)
    for s in states:
        for y, z in edges(s):
            g[y].add(z)
    return {k: frozenset(u) for k, u in g.items()}


def closure():
    states = set()
    todo = [FIRST]
    while todo:
        f = todo.pop()
        if f not in states:
            states.add(f)
            todo.extend(forward(f).values())
    return states


FRONT = closure()
ALL = frozenset().union(*FRONT)


@cache
def backward(states):
    g = defaultdict(set)
    for s in ALL:
        for y, z in edges(s):
            if z in states:
                g[y].add(s)
    return {k: frozenset(u) for k, u in g.items()}


@cache
def choices(front, back):
    return frozenset(dial(s) for s in front & back)


def span(v):
    a = sorted(v)
    return 40 - max(y - x for x, y in zip(a, a[1:] + [a[0] + 40]))


def proof():
    # Every combination is attainable if its intersection is nonempty.
    assert dial(START) == 37
    reachable = {FIRST}
    for _ in range(64):
        reachable = {u for v in reachable for u in forward(v).values()}
    assert reachable == {u for v in reachable for u in forward(v).values()}
    groups = {ALL}
    seen = set()
    exact = set()
    sizes = []
    for length in range(1, 82):
        seen.update(groups)
        groups = {
            u
            for b in groups
            for key, u in backward(b).items()
            if b != ALL or key[1] >= 0
        }
        cases = {choices(f, b) for b in groups for f in FRONT if f & b}
        assert ALL not in groups
        assert max(span(c) for c in cases) <= (4 if len(seen) == 1 else 3)
        exact.update(
            next(iter(c))
            for b in groups
            for f in reachable
            if len(c := choices(f, b)) == 1
        )
        sizes.append(len(exact))
        if groups <= seen:
            break
    assert groups <= seen and sizes[:16] == [
        8,
        20,
        26,
        29,
        31,
        32,
        33,
        33,
        33,
        33,
        33,
        34,
        35,
        37,
        39,
        40,
    ]
    print("phases, by word length", sizes[:16])
    print("reachable groups", len(FRONT), len(ALL), len(seen))


def quiet():
    # A separate control. 8 can read the two channels even if a final mark sends nothing to 3.
    def signature(s, n, both):
        result = []
        for _ in range(n):
            y, s = edges(s)[0]
            result.append(y if both else y[0])
        return tuple(result)

    for both, n in ((False, 20), (True, 19)):
        for count in (n - 1, n):
            # Retaining only the quiet letters suffices. The short control even allows the entire common past.
            fields = FRONT if count == n - 1 else [ALL]
            failures = set()
            for f in fields:
                table = defaultdict(set)
                for s in f:
                    table[signature(s, count, both)].add(dial(s))
                failures.update(tuple(sorted(v)) for v in table.values() if len(v) > 1)
            assert failures == ({(9, 10)} if count == n - 1 else set())
        print("8 and 3" if both else "8", n, "quiet marks suffice")

    # Quiet witness. Mark 11 follows the ten unknown decisions below.
    def deliver(g):
        y = []
        k = START
        for b in g:
            a, k = edges(k)[b]
            y.append(a)
        return y, k

    x, z = (deliver((0, 0, 0, 0, 0, 0, 0, 1, i, 1)) for i in (0, 1))
    assert x[0] == z[0] and dial(x[1]) == 9 and dial(z[1]) == 10
    assert signature(x[1], 18, True) == signature(z[1], 18, True)
    assert signature(x[1], 19, False) == signature(z[1], 19, False)
    assert signature(x[1], 19, True)[-1] == (2, 0, 0)
    assert signature(z[1], 19, True)[-1] == (2, 1, 0)
    assert signature(x[1], 20, False)[-1] == 0 and signature(z[1], 20, False)[-1] == 1


def native():
    lab = run_path(str(LIST / "run.py"))
    seqs = [(1, 1, 1, 0), (1, 1, 0, 1)]
    seqs.extend(g + (0, 0) for g in product((0, 1), repeat=6) if sum(g) == 3)
    seqs.extend((0, 0, 0, 0, 0, 0, 0, 1, i, 1) + (0,) * 20 for i in (0, 1))
    for prior in (False, True):
        row, a = lab["reps"](prior)
        for g in seqs:
            expect = OLD["model"](row, row["first"], g, 3000)
            for rev in (False, True):
                assert (
                    lab["run"](a, row["sites"], row["first"], 3000, bytes(g), rev)
                    == expect
                )
    print("Native matched", len(seqs) * 4, "trials")


def decode(word):
    # Include all observations through a receipt from 8 in 3's book.
    assert word and word[-1][1] >= 0
    prefix = [FIRST]
    for y in word:
        prefix.append(forward(prefix[-1])[y])
    suffix = ALL
    results = []
    for y, f in zip(reversed(word), reversed(prefix[:-1]), strict=True):
        suffix = backward(suffix)[y]
        c = choices(f, suffix)
        assert c
        results.append(c)
    return results[::-1]


def witness():
    for prior in (False, True):
        row = OLD["setup"](prior)

        def generate(g):
            return OLD["model"](row, row["first"], g, 3000)

        def final(g):
            s = START
            for bit in g:
                s = edges(s)[bit][1]
            return s

        orders = [g + (0, 0) for g in product((0, 1), repeat=6) if sum(g) == 3]
        worlds = [generate(g) for g in orders]
        assert len({final(g) for g in orders}) == 1
        assert len({(bytes(a[1]), bytes(a[6])) for a in worlds}) == 1
        candidates = decode(record(worlds[0][1], worlds[0][6], row))
        assert candidates[3] == {4, 5, 6, 7} == {dial(final(g[:3])) for g in orders}
        x, y = (1, 1, 1, 0), (1, 1, 0, 1)
        assert generate(x) == generate(y) and final(x) == final(y)
        assert dial(final(x[:3])) == 7 and dial(final(y[:3])) == 6
        print("Priority", prior, "same pair, same continuation", sorted(candidates[3]))


def replay():
    data = json.loads(decompress((LIST / "records.json.gz").read_bytes()))
    selected = [r for r in data if r["opening"] == 0 and not r["priority"]]
    for e in selected:
        n, q = e["panel"], e["q"]
        supply = OLD["PANEL"]
        count, length, deposit = supply["SIZES"][n]
        digest = sha256()
        size = Counter()
        bins = Counter()
        for i in range(count):
            g = supply["tickets"](n, 0, q, i)
            books = OLD["model"](ROW, e["first"], g, deposit)
            for b in books:
                digest.update(len(b).to_bytes(4, "little") + b)
            assert books[1].hex() == e["books"][i]
            obs = record(books[1], books[6], ROW)
            candidates = decode(obs)
            d = 37
            for t, v in enumerate(candidates, 1):
                assert d in v
                if 65 <= t < len(candidates):
                    size[len(v)] += 1
                    if len(v) == 1:
                        bins[d] += 1
                d = (d + 29 + g[t - 1]) % 40
        assert digest.hexdigest() == e["digest"]
        print(
            n,
            q,
            len(bins),
            "singleton phases, counts by remaining size",
            size,
            "missing",
            sorted(set(range(40)) - bins.keys()),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    proof()
    witness()
    quiet()
    if "--native" in sys.argv:
        native()
    if "--archive" in sys.argv:
        replay()
