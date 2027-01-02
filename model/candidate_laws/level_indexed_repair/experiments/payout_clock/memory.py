"""An alternative finite tag for one carried count, checked on directed payments."""
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

TWINS = run_path(str(Path(__file__).with_name("twins.py")))
SOURCE = TWINS["SOURCE"]
A = TWINS["A"]
DIGEST = "14879f9344fdf38cf41229c580b5cce5cd3ac6acbd947eacef7a64b868d7b745"


def advance(u, v, local, tag, modulus):
    """Update using only the two addresses and the two bounded residues."""
    if u == 19:
        return 1
    if v == 40:
        return 0
    step = (tag - local) % modulus
    if u == 40 or 2 * step < modulus:
        return step
    return 0


def compare(words, raw, rev, opening=None):
    books = A["P"]["decode"](words, rev)
    graph = A["T"]["predecessors"](books)
    current = dict.fromkeys(books, 0)
    if opening is not None:
        current = {u: pair[0] for u, pair in zip(A["D"], opening[1], strict=True)}
        assert current == {u: 121 if u == 19 else 119 if u == 40 else 120 for u in books}
    full, tags = {}, {}
    shown = []
    sizes = (4, 8, 16, 32)
    registers = {m: {u: v % m for u, v in current.items()} for m in sizes}
    mismatch = {}
    for e in TopologicalSorter(graph).static_order():
        u, i = e
        v = books[u][i - 1]
        if v > 0:
            source = graph[e][-1]
            assert source[0] == v
            # The full counter is used only for the comparison.
            old = current[u]
            current[u] = old + 1 if u == 19 else max(old, full[source])
            for m, r in registers.items():
                step = advance(u, v, r[u], tags[source][m], m)
                r[u] = (r[u] + step) % m
                if step != current[u] - old:
                    mismatch.setdefault(m, (u, i, v, old, full[source], step))
            if u == 40:
                shown.append(current[u])
        elif v < 0:
            full[e] = current[u]
            tags[e] = {m: r[u] for m, r in registers.items()}
    assert shown == (raw[1] if opening is not None else [max(0, f - 121) for f in raw[1]])
    assert 32 not in mismatch
    return mismatch


def single():
    raw = decompress(Path(__file__).with_name("single.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def short():
    data = decompress(Path(__file__).with_name("short.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "c21c9feede485603126a60f71ce211e1f7469c6818fd7488a0c2b3e539c2a773"
    batches = run_path(str(Path(__file__).with_name("acquire.py")))["SHORT"]
    for row, original in zip(json.loads(data), SOURCE["read"](), strict=True):
        key, opening, *cases = row
        assert row[:2] == original[:2]
        assert [tuple(g) for g, _, _ in cases] == batches
        misses = []
        for grants, words, raw in cases:
            SOURCE["replay"](key[0], opening, grants, words, raw)
            misses.append(compare(words, raw, key[0]))
            compare(words, raw, key[0], opening)
        assert misses[0][8] == (38, 3, 21, 0, 5, 0)
        assert misses[1][16] == (23, 9, 10, 0, 8, 0)


def check():
    short()
    base = SOURCE["read"]()
    workers = run_path(str(Path(__file__).with_name("acquire.py")))["WORKERS"]
    failures = []
    jumps = set()
    for panel in (base, TWINS["read"](), single()):
        for row, original in zip(panel, base, strict=True):
            key, opening, *cases = row
            assert row[:2] == original[:2]
            if len(cases[0][0]) == 8:
                assert len(cases) == len(workers)
            for i, (grants, words, raw) in enumerate(cases):
                f = compare(words, raw, key[0])
                compare(words, raw, key[0], opening)
                failures.append(f)
                shown = [0] + [max(0, v - 121) for v in raw[1]]
                jumps.update(v - u for u, v in zip(shown, shown[1:]))
                if len(grants) == 8:
                    assert grants == [1463 * int(u == workers[i]) for u in workers]
                    SOURCE["replay"](key[0], opening, grants, words, raw)
                    assert (8 in f) == (workers[i] in (8, 19))
                    if workers[i] == 19:
                        assert shown[5:7] == [32, 40]
                elif grants == [5140, 5140, 0]:
                    assert shown[34:36] == [32, 32]
    assert jumps == {0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 12}
    return {m: sum(m in f for f in failures) for m in (4, 8, 16, 32)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Errors by modulus in the first 50 purchases", check())
