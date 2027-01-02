"""An alternative finite tag for one carried count, checked on directed payments."""
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

TWINS = run_path(str(Path(__file__).with_name("twins.py")))
SOURCE = TWINS["SOURCE"]
A = TWINS["A"]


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


def compare(words, raw, rev):
    books = A["P"]["decode"](words, rev)
    graph = A["T"]["predecessors"](books)
    current = dict.fromkeys(books, 0)
    full, tags = {}, {}
    shown = []
    sizes = (4, 8, 32)
    registers = {m: dict.fromkeys(books, 0) for m in sizes}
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
                    mismatch.setdefault(m, (u, i))
            if u == 40:
                shown.append(current[u])
        elif v < 0:
            full[e] = current[u]
            tags[e] = {m: r[u] for m, r in registers.items()}
    assert shown == [max(0, f - 121) for f in raw[1]]
    assert 32 not in mismatch
    return set(mismatch)


def check():
    failures = []
    for panel in (SOURCE["read"](), TWINS["read"]()):
        for key, _, *rows in panel:
            for _, words, raw in rows:
                failures.append(compare(words, raw, key[0]))
    return {m: sum(m in f for f in failures) for m in (4, 8, 32)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Purchases with an error by modulus", check())
