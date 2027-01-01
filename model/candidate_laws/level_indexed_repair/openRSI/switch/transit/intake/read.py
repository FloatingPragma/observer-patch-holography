"""What do 0 and 5 predict about one another from the q97 intake closes?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import gcd
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[2] / "ratios.py"))
B, W = 0, 5
ROUND = {(B, W): 1, (W, B): 1}
OTHER = {(110, 83): 1, (83, 110): 1}

# Each line gives B outside W, then W outside B, with expected outer
# durations when all rounds agree. The replay tests which really need that.
NESTS = (
    ((227, 228, 252, 254, 11), (254, 255, 228, 230, 5)),
    ((227, 228, 251, 253, 14), (253, 254, 228, 230, 3)),
    ((233, 234, 258, 260, 20), (257, 258, 231, 233, 30)),
    ((233, 234, 257, 259, 18), (256, 257, 231, 233, 30)),
)


def add(x, y, b=1, a=1):
    """Sparse integer linear form a*x + b*y in the directed delays."""
    out = {k: u * a for k, u in x.items()}
    for k, v in y.items():
        m = out.get(k, 0) + b * v
        if m:
            out[k] = m
        else:
            out.pop(k, None)
    return out


def reduce_row(x, pivots, insert=False):
    """Exact membership test. Only zero versus nonzero matters."""
    while x:
        p = max(x)
        if p not in pivots:
            if insert:
                pivots[p] = x
            break
        y = pivots[p]
        x = add(x, y, -x[p], y[p])
        m = gcd(*x.values())
        if m > 1:
            x = {k: v // m for k, v in x.items()}
    return x


def payments(words, succ, resident):
    """Only first service after a receipt run, at initially occupied readers."""
    for v, word in words.items():
        if v not in resident:
            continue
        end = None
        for i, (incoming, u) in enumerate(word):
            if incoming:
                end = i
            elif end is not None and i <= end + 3 and u in resident:
                (j,) = [k for peer, k in succ[v, i] if peer == u]
                assert words[u][j] == (1, v)
                while j + 1 < len(words[u]) and words[u][j + 1][0]:
                    j += 1
                yield (v, end), (u, j)


def forest(edges, pivots):
    """Write every close as a component origin plus a signed path sum."""
    adj = defaultdict(list)
    for a, b in edges:
        d = a[0], b[0]
        adj[a].append((b, d, 1))
        adj[b].append((a, d, -1))
    path, root = {}, {}
    for s in adj:
        if s in path:
            continue
        path[s] = {}
        root[s] = s
        todo = [s]
        for v in todo:
            for u, d, b in adj[v]:
                if u not in path:
                    path[u] = add(path[v], {d: b})
                    root[u] = s
                    todo.append(u)
    for a, b in edges:
        assert root[a] == root[b]
        change = add(path[b], path[a], -1)
        loop = add(change, {(a[0], b[0]): 1}, -1)
        assert sum(loop.values()) == 0
        reduce_row(loop, pivots, True)
    return path, root


def fit(pred, succ, edges, path, root, shift=None, signs=(-1, 0, 1)):
    """Exhibit strict assignments at the specified perturbations of the link prices."""
    if shift is None:
        shift = {(83, 114): 1, (110, 83): -1}
    degree = {v: len(parents) for v, parents in pred.items()}
    order = [v for v, k in degree.items() if not k]
    for v in order:
        for u in succ[v]:
            degree[u] -= 1
            if not degree[u]:
                order.append(u)
    assert len(order) == len(pred)
    for sign in signs:

        def price(d):
            return 10000 + sign * shift.get(d, 0)

        offset = {
            v: sum(x * price(k) for k, x in row.items()) for v, row in path.items()
        }
        origin = dict.fromkeys(root.values(), 0)
        for _ in range(len(origin) + 2):
            times = {}
            changed = False
            for v in order:
                low = max((times[u] + 1 for u in pred[v]), default=0)
                if v in root:
                    s = root[v]
                    if origin[s] + offset[v] < low:
                        origin[s] = low - offset[v]
                        changed = True
                    times[v] = origin[s] + offset[v]
                else:
                    times[v] = low
            if not changed:
                break
        assert not changed
        assert all(times[v] > times[u] for v in order for u in pred[v])
        assert all(times[b] - times[a] == price((a[0], b[0])) for a, b in edges)


def enclosure(pred, succ, outer, inner):
    """Use transitive order through all the recorded events."""
    first, last = [], []
    for p in outer:
        before = R["reached"](pred, p)
        after = R["reached"](succ, p)
        first.append(
            min((j for j, q in enumerate(inner) if q in after), default=len(inner))
        )
        last.append(max((j for j, q in enumerate(inner) if q in before), default=-1))
    return max(
        F(last[j] - first[i], j - i) for j in range(len(outer)) for i in range(j)
    )


def withheld(edges, trial, receipt):
    # Use the common-round hypothesis only in this separate check.
    others = [
        (a, b) for a, b in edges if 46 not in (a[0], b[0]) and {a[0], b[0]} != {B, W}
    ]
    path, root = forest(others, {})

    def difference(a, b):
        if a in root and root[a] == root.get(b):
            return sum(path[b].values()) - sum(path[a].values())
        return None

    counts = Counter(difference(a, b) for a, b in edges if {a[0], b[0]} == {B, W})
    assert counts == {1: (62, 54, 58, 58)[trial], None: (4, 12, 11, 11)[trial]}
    if trial == 0:
        for (x, y), (i, j, k, last, n) in zip(((B, W), (W, B)), NESTS[0], strict=True):
            assert difference(receipt[x, i], receipt[x, j]) == 2 * n
            assert difference(receipt[y, k], receipt[y, last]) == 2 * (n - 1)
    return counts


def read(panel, trial, pivots):
    words, pred, succ, receipt = R["read"](panel)
    resident = {int(v) for v, s in panel[1]["start"].items() if s[2] == 1}
    assert len(resident) == 162 and {3, B, W, 12, 83, 110} <= resident
    edges = list(payments(words, succ, resident))
    path, root = forest(edges, pivots)
    fit(pred, succ, edges, path, root)
    counts = withheld(edges, trial, receipt)
    book = {
        v: [
            (v, i)
            for i, (inc, _) in enumerate(words[v])
            if inc and (i + 1 == len(words[v]) or not words[v][i + 1][0])
        ]
        for v in (B, W)
    }
    credit = {p: n for (_, n), p in receipt.items()}

    def delta(a, b):
        assert root[a] == root[b]
        return add(path[b], path[a], -1)

    if trial >= 2:
        for last, u, payer, n, reference in [
            (21, 22, 79, 35, ROUND),
            (29, 30, 83, 29, OTHER),
        ]:
            a, b, c = receipt[110, last], receipt[payer, n], receipt[110, u]
            assert (a, b) in edges and (b, c) in edges
            assert not reduce_row(add(delta(a, c), reference, -1), pivots)

    for (x, y), (i, j, k, last, n) in zip(((B, W), (W, B)), NESTS[trial], strict=True):
        assert enclosure(pred, succ, book[x], book[y]) == 2
        a, b = receipt[x, i], receipt[x, j]
        c, d = receipt[y, k], receipt[y, last]
        assert book[x].index(b) - book[x].index(a) == 1
        assert book[y].index(d) - book[y].index(c) == 2
        assert (a, c) in edges and (d, b) in edges
        outer, inner = delta(a, b), delta(c, d)
        assert sum(outer.values()) == 2 * n and sum(inner.values()) == 2 * (n - 1)
        assert not reduce_row(add(add(outer, inner, -1), ROUND, -1), pivots)

    records = []
    for v in (B, W):
        for a, b in pairwise(book[v]):
            gap = delta(a, b)
            n, r = divmod(sum(gap.values()), 2)
            assert not r and n > 0
            records.append((trial, v, credit[a], credit[b], n, add(gap, ROUND, -n)))
    return records, counts, len(pred)


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert (
            sha256((R["LOOPS"] / (name + ".json.gz")).read_bytes()).hexdigest()
            == digest
        )
    pivots = {}
    all_gaps = []
    held = Counter()
    total = 0
    for i, panel in enumerate(R["H"]["panels"]()):
        gaps, check, events = read(panel, i % 4, pivots)
        all_gaps.extend(gaps)
        held.update(check)
        total += events
    assert (total, len(pivots), len(all_gaps)) == (78080, 210, 826)
    assert held == {1: 464, None: 76}
    difference = add(OTHER, ROUND, -1)
    assert reduce_row(difference, pivots)
    affected = Counter()
    for trial, v, x, y, n, residual in all_gaps:
        if reduce_row(residual, pivots):
            assert not reduce_row(add(residual, difference, -1), pivots)
            affected[trial, v, x, y, n] += 1
    assert affected == {
        (2, B, 231, 232, 20): 2,
        (3, B, 231, 232, 20): 2,
        (2, W, 257, 258, 30): 2,
        (3, W, 256, 257, 30): 2,
    }
    print("Both enclosure ratios 2 on each of eight trials.")
    print(
        "210 independent equations. 818 gaps fixed in B-W rounds. Eight use 110's contrast."
    )
    print(
        "With 46 and the B-W payments removed, 464 path checks and 76 disconnected pairs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
