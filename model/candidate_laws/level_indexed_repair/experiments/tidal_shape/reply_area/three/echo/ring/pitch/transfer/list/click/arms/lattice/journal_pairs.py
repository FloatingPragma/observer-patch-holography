"""Check every pair of local stops by testing branches of the two prefix trees."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "check.py"))
PANEL = CHECK["L"]
REPORTS = run_path(str(HERE.parent / "twins/check.py"))["reports"]
END = (-1, -1)


def books():
    raw = decompress(PANEL["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == CHECK["BOOKS"]
    groups = defaultdict(dict)
    for rec, expected in zip(json.loads(raw), PANEL["cases"](), strict=True):
        pr, k, w, log, words = rec
        assert (pr, k, tuple(w)) == expected
        b = tuple(map(bytes.fromhex, words))
        assert PANEL["P"]["triggers"](b, pr, w) == log
        # Match each working issue to the next receipt on that link. As in
        # the paired experiment only 40 and 19 register foreign receipt counts.
        fronts = REPORTS(pr, b)
        pair = []
        for i, marks in zip((0, 7), reversed(fronts), strict=True):
            assert set(b[i]) == {0, 1, 2, 3} and b[i].count(3) == len(marks)
            it = iter(marks)
            pair.append(tuple((x, next(it) if x == 3 else -1) for x in b[i]) + (END,))
        groups[pr, k][tuple(w)] = tuple(pair)
    return groups


def branches(words):
    """At each fork return its one-based entry number and child trial sets."""
    pending = [(set(words), 0)]
    while pending:
        group, start = pending.pop()
        if len(group) < 2:
            continue
        for j, entries in enumerate(zip(*(words[k][start:] for k in group)), start):
            if len(set(entries)) > 1:
                children = defaultdict(set)
                for k in group:
                    children[words[k][j]].add(k)
                yield j + 1, tuple(children.values())
                pending.extend((part, j + 1) for part in children.values())
                break


def has_cycle(edges):
    # Repeatedly remove leaves. Any surviving finite graph has a cycle.
    while edges:
        left, right = (Counter(side) for side in zip(*edges))
        core = {(a, b) for a, b in edges if left[a] > 1 and right[b] > 1}
        if core == edges:
            return True
        edges = core
    return False


def audit(rows):
    left, right = [list(branches({k: v[i] for k, v in rows.items()})) for i in (0, 1)]
    hits = []
    for (n, x), (m, y) in product(left, right):
        edges = {(i, j) for i, a in enumerate(x) for j, b in enumerate(y) if a & b}
        if has_cycle(edges):
            hits.append((n, m))
    return (len(left), len(right)), hits


def registrations():
    """Register the two sponsors on copies and check every reconstructed report."""
    from dataclasses import replace

    reader = run_path(str(HERE.parent / "register.py"))
    native = reader["N"]
    ids = PANEL["P"]["IDS"]
    for pr, k, w, log, raw in json.loads(decompress(PANEL["BOOK"].read_bytes())):
        if k == 0 and w == [0, 0, 0]:
            app, idx = reader["SWAP"](reader["A"]["apparatus"](pr), 40, 19)
            assert idx[40] == 0 and idx[19] == app.bea
        stock = app.stock.copy()
        for u in PANEL["OPEN"][k]:
            stock[idx[u]] += 1
        expected, gates = PANEL["P"]["simulate"](PANEL["OPEN"][k], w, pr)
        assert [x.hex() for x in expected] == raw
        marks = REPORTS(pr, expected)
        for rev in (False, True):
            r = native["reserve"](
                native["Settlement"](replace(app, stock=stock)),
                {int(idx[u]): n for u, n in PANEL["costs"](w).items()},
            )
            end = 2 * PANEL["P"]["TURNS"]
            r.advance(limit=gates[0][0], reverse=rev)
            for (t, who), (until, _) in zip(
                gates, gates[1:] + [(end, [])], strict=True
            ):
                assert r.progress[0] == t
                native["advance_reserved"](
                    r, [int(idx[u]) for u in who], limit=until - t, reverse=rev
                )
            assert not r.remaining
            assert tuple(r.words(idx[u]).tobytes() for u in ids) == expected
            for j, u in enumerate((40, 19)):
                assert r.front[j, : int(r.credit[idx[u]])].tolist() == marks[j]
    print("Registered copies match both traversals.")


def check():
    counts = [(55, 62), (54, 62), (53, 60), (54, 63)]
    control = [[(236, 225)], [(677, 677)], [], []]
    groups = books()
    for pr, k in product((False, True), range(4)):
        rows = groups[pr, k]
        assert len(rows) == 64
        assert audit(rows) == (counts[k], [])
        plain = {
            w: tuple(tuple(x for x, _ in book) for book in pair)
            for w, pair in rows.items()
        }
        _, hits = audit(plain)
        assert hits == control[k]
        if k == 0:
            pairs = [plain[i, 0, 0] for i in range(4)]
            x, y = zip(*pairs, strict=True)
            assert len(set(w[:235] for w in x)) == len(set(w[:224] for w in y)) == 1
            assert [w[235] for w in x] == [3, 3, 0, 0]
            assert [w[224] for w in y] == [3, 1, 1, 3]
            assert [
                [v for code, v in rows[i, 0, 0][0] if code == 3][31] for i in range(4)
            ] == [30, 31, 31, 31]
        print(pr, k, counts[k], "no marked cycles, unmarked", hits)
    # A positive control with the same two registered observers. The native
    # expanded-book digests include both clocks and all partner marks.
    paired = run_path(str(HERE.parent / "twins/exchange/paired.py"))
    count = 0
    for (key, n), cases in paired["collect"]().items():
        if n == 1:
            continue
        off, _ = paired["inspect"](key, n, cases)
        graph = {(a[1][off - 1], b[1][off - 1]) for a, b in cases.values()}
        assert len(graph) == 4 and has_cycle(graph)
        count += 1
    assert count == 100
    print(count, "marked four-cycles on the paired releases")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    if "--native" in sys.argv:
        registrations()
