"""Check the relation, actual local triggers and how long the other readings agree."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
M = run_path(str(HERE.parent / "read.py"))
Q = A["Q"]
PAST = run_path(str(HERE.parent / "past/read.py"))
DIGEST = "b0c5fbcf78e5252bcb086c49a4dd6a6d961938c39703f80212da3a3dcbbf4a1a"
SIGNS = ("fbf", "fbo", "obf", "obo")


def triggers(chart, roles, k, history):
    # Use the actual marks on each book. Only the audit checks for simultaneity.
    x, b, c, _, _, _, payer = roles
    when = {}
    for site, letter, j in ((x, "X", 2 * k - 1), (c, "C", 2 * k + 3)):
        bursts = [
            (inc, list(series))
            for inc, series in groupby(
                (
                    (i, op)
                    for i, f in enumerate(history, 1)
                    for op in bytes.fromhex(f.get(str(site), ""))
                ),
                key=lambda pair: pair[1] % 8 >= 3,
            )
        ]
        index = [i for i, (inc, _) in enumerate(bursts) if inc][j - 1]
        block = bursts[index + (site == c)][1]
        assert len({tick for tick, _ in block}) == 1
        when[letter] = block[-1][0]
    slot = chart[b][1].index(payer) + 3
    when["B"] = [
        i
        for i, f in enumerate(history, 1)
        for op in bytes.fromhex(f.get(str(b), ""))
        if op % 8 == slot
    ][k - 1]
    return when


def answer(chart, roles, k, word):
    _, _, _, t, y, clock, _ = roles
    groups = [
        (inc, list(items))
        for inc, items in groupby(enumerate(word, 1), lambda item: item[1] % 8 >= 3)
    ]
    marks = []
    for i, (inc, ops) in enumerate(groups[:-1]):
        if not inc:
            continue
        heard = [chart[t][1][op % 8 - 3] for _, op in ops]
        if clock in heard:
            assert heard.count(clock) == 1
            marks.append((int(y in heard), groups[i + 1][1][0][0]))
    assert len(marks) >= k + 3
    return marks[k + 2]


def samples():
    data = decompress(A["FILE"].read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    raw = Q["load"]()
    rows = [r for r in A["M"]["openings"]() if r[2][1] == "b"]
    for (n, s, key, early, starts), (nn, ss, label, state, marks) in zip(
        json.loads(data), rows, strict=True
    ):
        assert (n, s, key) == (nn, ss, label)
        _, readers, rings, chart, _ = Q["LAB"]["layout"](n)
        roles = A["sites"](rings, chart)
        t = roles[3]
        row = raw[f"{n}/{s}"][key]
        assert early == row[0]
        books, _ = Q["validate_release"](chart, rings, key, row)
        opening = (
            tuple(state[sorted(chart).index(t)]),
            tuple(tuple(x) for x in early if t in x[:2]),
        )
        for k, (trials, (lengths, _)) in enumerate(zip(starts, marks, strict=True), 1):
            pos = 4 * k - 2
            cut = M["R"]["T"]["CHECK"](chart, books, lengths, readers[1], k)
            for mode, (issued, history) in zip(A["CONFIGS"], trials, strict=True):
                assert len(history) == pos + 40
                for frame in history:
                    M["R"]["frame"](chart, frame)
                receipts = triggers(chart, roles, k, history)
                assert issued == {v: receipts[v] for v in mode}
                assert all(issued[v] == pos + (v == "C") * 8 for v in mode)
                assert all(cut[v] == M["word"](history[:pos], v) for v in chart)
                pages = {v: M["word"](history, v) for v in chart}
                if not mode:
                    assert all(books[v].startswith(pages[v]) for v in chart)
                assert max(pages[t]) < 6 if n == 202 else max(pages[t]) == 21
                bit, close = answer(chart, roles, k, pages[t])
                yield (
                    n,
                    s,
                    k,
                    key,
                    mode,
                    opening,
                    bit,
                    close,
                    pages,
                    chart,
                    roles,
                    readers,
                    early,
                )


def later(chart, pages, t, close, readers, k):
    # Local precedence plus each issue before its own delivery. The path
    # calculation never uses the lane-turn index or a date assigned to it.
    histories, parents = PAST["histories"](chart, [], {}, pages, {})
    reachable = {histories[t][close]}
    for event, preceding in parents.items():
        if reachable.intersection(preceding):
            reachable.add(event)
    for u, *_ in readers:
        assert histories[u][6 * k + 30] in reachable


def check():
    groups = defaultdict(dict)
    arms = defaultdict(dict)
    ids = defaultdict(dict)
    extended = defaultdict(dict)
    counts = Counter()
    for (
        n,
        s,
        k,
        key,
        mode,
        opening,
        bit,
        close,
        pages,
        chart,
        roles,
        readers,
        early,
    ) in samples():
        t = roles[3]
        page = pages[t]
        groups[n, s, k, mode][key] = bit, (opening, page[:close]), (opening, page)
        if n == 202 and mode in ("XBC", "BC"):
            later(chart, pages, t, close, readers, k)
            arms[s, k, key][mode] = tuple(pages[u] for u, *_ in readers)
            begin = 6 * k + 15
            split = mode == "XBC" and key[0] == key[2]
            assert page[begin : begin + 6] == (
                bytes([4, 1, 3, 5, 2, 0]) if split else bytes([3, 4, 5, 1, 2, 0])
            )
            assert close == begin + 4 + split
            if mode == "XBC":
                # Extra disclosure on a copy, not part of reading the paid slots.
                copied, _ = PAST["histories"](chart, early, {}, pages, ids[s, k])
                extended[s, k][key] = copied[t]
    assert len(groups) == 100
    for (n, s, k, mode), records in groups.items():
        bits, prefix, full = zip(*(records[z] for z in SIGNS), strict=True)
        works = mode == "XBC" and (n == 202 or k == 1)
        assert bits == ((0, 1, 1, 0) if works else (1, 1, 1, 1))

        def same(z):
            return z[0] == z[3] and z[1] == z[2]

        assert same(prefix)
        if works:
            assert same(full) and len(set(full)) == 2
            counts["perfect", n] += 1
        if mode == "XBC":
            counts["correct", n] += sum(
                i == j for i, j in zip(bits, (0, 1, 1, 0), strict=True)
            )
            counts["long prefix", n] += same(full)
            if n == 202:
                a, b, *_ = full
                assert len(a[1]) == len(b[1]) == 6 * k + 59
                assert [
                    i
                    for i, (x, y) in enumerate(zip(a[1], b[1], strict=True), 1)
                    if x != y
                ] == list(range(6 * k + 16, 6 * k + 20))
    assert len(arms) == 48
    for (_, k, key), records in arms.items():
        left, middle, right = records["XBC"]
        u, v, w = records["BC"]
        assert (left, middle) == (u, v)
        assert right[: 6 * k + 30] == w[: 6 * k + 30]
        if key[0] == key[2]:
            first = next(i for i, (x, y) in enumerate(zip(right, w), 1) if x != y)
            assert first in (6 * k + 33, 6 * k + 34)
        else:
            assert right == w
    for cells in extended.values():
        assert len(cells) == 4
        assert (
            next(i for i, h in enumerate(zip(*cells.values())) if len(set(h)) == 4) == 5
        )
    assert counts == {
        ("perfect", 202): 12,
        ("perfect", 5): 2,
        ("correct", 202): 48,
        ("correct", 5): 20,
        ("long prefix", 202): 12,
        ("long prefix", 5): 4,
    }
    print("Correct signs by level: 202, 48/48. 5, 20/32. Every omission reads 1.")
    print(
        "14/20 exact four-case distinctions. Through the answer, all 20 hide both individual signs."
    )
    print(
        "48 matched controls preserve all three reader prefixes past a causal chain from T."
    )
    print(
        "With earlier histories copied along internal payments, T has all four cases at entry 5."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
