"""Read the observer books through clearance on both small collars and the guarded chart."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "read.py"))
DIGEST = (
    "026607fd60e96c16126e1c6b7a6ba88165490e4ef5dc8935e8692b6d257e6db2",
    "261215b181541785ebf7ab09c463da364e4818d1317914192501ea27d974cbdf",
)


def first(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b), 1) if x != y),
        None if a == b else min(len(a), len(b)) + 1,
    )


def when(word, number, slot=None, following=False):
    groups = [
        (inc, list(block))
        for inc, block in groupby(enumerate(word, 1), lambda x: x[1] % 8 >= 3)
    ]
    i = [
        i
        for i, (inc, block) in enumerate(groups)
        if inc and (slot is None or any(op % 8 == slot for _, op in block))
    ][number - 1]
    return groups[i + following][1][-1][0]


def counts(chart, early, pages):
    # Include launch transfers, which vary between the four preparations.
    result = {}
    for v, z in pages.items():
        assert max(z) < 6
        result[v] = [z.count(i) for i in range(6)]
    for u, v, *_ in early:
        result[u][chart[u][0].index(v)] += 1
        result[v][chart[v][1].index(u) + 3] += 1
    return tuple(tuple(result[v]) for v in sorted(result))


def follows(chart, pages, t, close, readers, k):
    # Trace from the closing issue through matched (sender,receiver,ordinal)
    # pairs. Only the first usable issue per direction can improve a date.
    # All the internal payloads are zero here, as checked by counts().
    from collections import deque

    queue = deque([t])
    reached = {t: close - 1}
    while queue:
        u = queue.popleft()
        for slot, v in enumerate(chart[u][0]):
            if v not in chart:
                continue
            issue = pages[u].find(bytes([slot]), reached[u])
            if issue < 0:
                continue
            prior = pages[u].count(bytes([slot]), 0, issue)
            ticket = bytes([3 + chart[v][1].index(u)])
            reply = -1
            for _ in range(prior + 1):
                reply = pages[v].index(ticket, reply + 1)
            if reply < reached.get(v, len(pages[v])):
                reached[v] = reply
                queue.append(v)
    for u, *_ in readers:
        assert reached[u] < 6 * k + 30


def review(full, short):
    data = decompress(
        (HERE / ("full.json.gz" if full else "clear.json.gz")).read_bytes()
    )
    assert sha256(data).hexdigest() == DIGEST[full]
    _, readers, rings, chart, _ = L["Q"]["LAB"]["layout"](202)
    roles = L["A"]["sites"](rings, chart)
    x, b, c, t, _, _, payer = roles
    slot = chart[b][1].index(payer) + 3
    books = defaultdict(dict)
    arms = defaultdict(dict)
    totals = defaultdict(set)
    guards = set()
    panel = {}
    cases = set()
    for n, s, key, early, studies in json.loads(data):
        assert n == 202 and (s, key) not in cases
        cases.add((s, key))
        for (k, late, fund, hexes, *guard), ids in zip(
            studies, product(range(1, 7), range(2)), strict=True
        ):
            assert (k, late) == ids
            assert len(guard) == int(full)
            guards.update(guard)
            pages = {int(v): bytes.fromhex(z) for v, z in hexes.items()}
            assert pages.keys() == chart.keys()
            tickets, opening, prefix = short[s, k, key]
            assert tickets == early
            if not late:
                assert all(pages[v].startswith(prefix[v]) for v in chart)
            assert fund == {
                str(x): when(pages[x], 2 * k - 1 + late),
                str(b): when(pages[b], k, slot),
                str(c): when(pages[c], 2 * k + 3, following=True),
            }
            totals[s].add(counts(chart, early, pages))
            word = pages[t]
            answer, close = L["answer"](chart, roles, k, word)
            assert answer == int(late or key[0] != key[-1])
            assert close == 6 * k + 20 - answer
            follows(chart, pages, t, close, readers, k)
            arms[s, k, key][late] = tuple(pages[u][: 6 * k + 30] for u, *_ in readers)
            books[s, k, late][key] = (opening, word[:close], word)
            if full:
                canonical = tuple(pages[v] for v in sorted(chart))
                assert panel.setdefault((key, k, late), canonical) == canonical
    assert cases == set(product(range(2), L["SIGNS"]))
    assert len(arms) == 48 and all(r[0] == r[1] for r in arms.values())
    assert all(len(v) == 1 for v in totals.values())
    leaks = defaultdict(list)
    lengths = set()
    for (s, k, late), g in sorted(books.items()):
        starts, shorter, z = zip(*(g[key] for key in L["SIGNS"]), strict=True)
        assert len(set(starts)) == 1 and z[0] == z[3]
        assert shorter[1] == shorter[2] and len(set(shorter)) == 2 - late
        lengths.add((s, len(z[0])))
        assert len(set(map(len, z))) == 1
        if late:
            assert first(z[1], z[2]) == 6 * k + 29 and len(set(z)) == 2
        else:
            leaks[s].append(first(z[1], z[2]))
    differences = {
        first(d[2], books[1, k, late][key][2])
        for (s, k, late), grp in books.items()
        if not s
        for key, d in grp.items()
    }
    if not full:
        assert lengths == {(0, 727), (1, 851)} and differences == {161, 167, 203}
        assert leaks == {
            0: [235, 161, None, 289, 280, 235],
            1: [None, 259, None, None, None, None],
        }
    else:
        assert (
            guards == {97}
            and lengths == {(0, 1133), (1, 1133)}
            and differences == {None}
        )
        assert all(z == [None, None, None, None, 736, None] for z in leaks.values())
        print(
            "Last active shell 97. Only start 5 splits the opposite pair at entry 736."
        )
    print(
        "Full" if full else "Bounded",
        "96 answers, 48 matched reader triples, identical signed counts across 52 stations within each scan.",
    )


def check():
    short = {
        (s, k, key): (early, opening, pages)
        for n, s, k, key, mode, opening, _, _, pages, *_, early in L["samples"]()
        if n == 202 and mode == "XBC"
    }
    assert len(short) == 48
    review(False, short)
    review(True, short)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
