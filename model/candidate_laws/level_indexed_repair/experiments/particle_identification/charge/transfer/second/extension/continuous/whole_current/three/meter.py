"""Two readers. The second retains exactly sixteen neutral notebooks."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
Q, C, W, M, panel = (p[k] for k in ("Q", "C", "W", "mono", "panel"))
# Assign each signed worker one of its working payees. First take all
# neighbours of monochromatic triples. Then cover pairs, then singletons.
anchors = {i: m for m in M for i in C(m)}
assert len(anchors) == 21
left = Q.keys() - anchors.keys()
for i in sorted(left):
    candidates = [v for v in C(i) if W(v)]
    anchors[i] = min(candidates, key=lambda u: (-len(set(C(u)) & left), u))
listeners = set(anchors.values())
assert len(listeners) == 16 and M.keys() <= listeners and listeners.isdisjoint(Q)
assert all(len({anchors[u] for u in C(m)}) == 1 for m in M)
# No old signed-worker journal enters the decoder.
edges = anchors | {m: min(C(m)) for m in M}
a = Q | {m: -v for m, v in M.items()}


def table():
    values = {}
    for i in panel:
        b = [0]
        for v in C(i):
            b.append(
                b[-1]
                + Q.get(i, 0)
                - Q.get(v, 0)
                - 3 * a.get(i, 0) * int(v == edges.get(i))
            )
        assert b.pop() == 0
        values[i] = tuple(b)
    return values


B = table()


def directions(survey):
    return {u: next(w for w in bytes.fromhex(survey[str(u)]) if w < 3) for u in panel}


def difference(before, after):
    return sum(B[u][after[u]] - B[u][before[u]] for u in panel)


def corrections(old, reverse):
    assert old.keys() == listeners
    result = {}
    for v, raw in old.items():
        data = bytes.fromhex(raw)
        payers = sorted((u for u in C(v) if W(u)), reverse=reverse)
        tally = Counter(data)
        total = sum(
            Q[u] * tally[3 + k] for k, u in enumerate(payers) if anchors.get(u) == v
        )
        if v in M:
            total -= M[v] * tally[C(v).index(edges[v])]
        result[v] = total
    return result


def read(before, after, old, reverse):
    raw = difference(before, after)
    integer = raw + 3 * sum(corrections(old, reverse).values())
    return raw % 3, integer
