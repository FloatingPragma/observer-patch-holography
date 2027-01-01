"""Verify the history count and the separation using integers and fractions."""

from collections import Counter
from fractions import Fraction as Rat
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exits.py"))
A, D, F, PATHS, M, R, SITES, START = (
    E[k] for k in ("A", "D", "F", "PATHS", "M", "R", "SITES", "START")
)
BASE = [E["Q"][path] for path in PATHS]
CHANGES = E["directions"]()
HASH = "a05ebf3cb2854446729d24d2d746412e8d80fd4c109e252368ad79875f6cffdd"
UNIT = 10**15
GRID = 10**21


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Rat, row))
        for j in range(len(v)):
            c = v[j]
            if c:
                if j not in pivots:
                    pivots[j] = [x/c for x in v]
                    break
                v = [x-c*y for x, y in zip(v, pivots[j])]
    return len(pivots)


def margins():
    columns = [D["margins"](Counter({p: 1})) for p in PATHS]
    rows = [[col[j][k] for col in columns] for j in range(3)
            for k in sorted({k for col in columns for k in col[j]})]
    assert len(PATHS) == 51 and rank(rows) == 48 and rank(CHANGES) == 3
    assert sum(BASE) == 216 and min(BASE) == 1
    for d in CHANGES:
        assert all(dot(row, d) == 0 for row in rows)
        assert sum(d) == 0
        assert Counter(m for m, x in zip(BASE, d) if x) == {6: 2, 2: 4, 1: 2}
        for i, x in enumerate(d):
            if x:
                alt = [j for j, p in enumerate(PATHS)
                       if p[:-1] == PATHS[i][:-1] and p[-1][0] == PATHS[i][-1][0]
                       and i != j]
                assert len(alt) == 1 and BASE[alt[0]] == BASE[i] and d[alt[0]] == -x
        for sign in (-1, 1):
            h = Counter({p: w+sign*x for p, w, x in zip(PATHS, BASE, d)})
            assert min(h.values()) == 0
            assert F["totals"](h) == F["totals"](E["Q"])
        assert all(sum(d[i] for i in range(51) if BASE[i] == m) == 0 for m in set(BASE))
    assert all(sum(x != 0 for x in v) <= 1 for v in zip(*CHANGES))


def graph():
    vertices = [(START, ())]
    edges = []
    support = {(s, u): {v for v, _ in R[s, u][0]} for s in M for u in SITES}
    assert START == (0, 0, 0, 0)
    for i, (s, blocked) in enumerate(vertices):
        for b in SITES:
            if b in blocked:
                continue
            t = M[s][b]
            pending = []
            for c in SITES:
                if not support[s, c].isdisjoint(support[s, b]):
                    continue
                assert R[t, c][0] == R[s, c][0]
                assert R[M[s][c], b][0] == R[s, b][0]
                assert M[t][c] == M[M[s][c]][b]
                if c < b or c in blocked:
                    pending.append(c)
            target = t, tuple(pending)
            if target not in vertices:
                vertices.append(target)
            edges.append((i, vertices.index(target), PATHS.index(R[s, b][0])))
    assert len(vertices) == 161 and len(edges) == 471
    # Every vertex is reached in the enumeration. Check the return to 0.
    back = {0}
    while True:
        new = back | {i for i, j, _ in edges if j in back}
        if new == back:
            break
        back = new
    assert len(back) == len(vertices)
    return vertices, edges


def small_check(edges):
    # An independent count by all 4^6 words. Grant positions are implicit
    # in an issue without a preceding receipt in the cleared unit protocol.
    seen = set()
    accepted = 0
    step = {(i, PATHS[h][0][0]): j for i, j, h in edges}
    assert len(step) == len(edges)
    for seq in product(SITES, repeat=6):
        s, records, i = START, [], 0
        for u in seq:
            records.append((s, u, R[s, u][0]))
            s = M[s][u]
            i = step.get((i, u))
        journal = tuple(A["books"](records).values())
        assert (journal not in seen) == (i is not None)
        accepted += int(i is not None)
        seen.add(journal)
    assert len(seen) == accepted == 1113


def order_count(rows):
    # Compile a predecessor mask from the ordered paths at each worker.
    # The ready set consists of at most four paths (distinct starting homes).
    last, dep = {}, []
    for i, (_, _, p) in enumerate(rows):
        workers = {u for u, _ in p}
        dep.append(sum(1 << j for j in {last[u] for u in workers if u in last}))
        for u in workers:
            last[u] = i
    children = [[] for _ in dep]
    for i, mask in enumerate(dep):
        while mask:
            bit = mask & -mask
            children[bit.bit_length()-1].append(i)
            mask -= bit

    known = {0: 1}

    def visit(left, ready):
        if left not in known:
            ways = 0
            assert ready
            for i in ready:
                rest = left ^ (1 << i)
                free = {j for j in children[i] if not dep[j] & rest}
                ways += visit(rest, (ready - {i}) | free)
            known[left] = ways
        return known[left]

    return visit((1 << len(dep))-1, {i for i, x in enumerate(dep) if not x})


def weighting():
    # Reweight a fixed menu of signed books, all from one traversal.
    def runs(module, name):
        raw = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == module["DIGEST"]
        for plan, bank in zip(module["plans"](), json.loads(raw), strict=True):
            yield plan[0], A["native"](bank, plan[-1])

    counts = {s: order_count(rows) for s, rows in runs(E, "exits")}
    print("Funding orders per book tuple", counts)
    assert counts == {0: 31104000, 1: 46656000, -1: 13824000}
    joint = run_path(str(HERE / "joint.py"))
    total, hit, fair = Counter(), Counter(), Counter()
    for s, rows in runs(joint, "joint"):
        weight = order_count(rows)
        hub = A["books"](rows)[0]
        assert sum(u is not None for u, _ in hub[:108]) == 105
        assert hub[108] in ((7, 0), (None, 0))
        total[s] += weight
        if hub[108][0] == 7:
            fair[s] += 1
            hit[s] += weight
    assert fair == {0: 2, 1: 2, -1: 2}
    assert total[0] == total[1] and 322*total[-1] == 123*total[0]
    prob = {s: Rat(hit[s], total[s]) for s in total}
    assert prob == {0: Rat(156, 161), 1: Rat(156, 161), -1: Rat(21, 41)}
    print("Receipt from 7 just before issue 109 under equal order weights", prob)


def funding_bound():
    # At equal weight per grant order all 4 buyers are available at each
    # opening. Solve for three telescoping corrections to the route scores.
    states = sorted(E["V"]["OPENINGS"])
    size = len(states)
    assert size == 54 and states[0] == START
    for b in SITES:
        assert {M[s][b] for s in states} == set(states)
    seen = {START}
    for _ in states:
        seen |= {M[s][b] for s in seen for b in SITES}
    assert seen == set(states)
    assert all(sum(m*sum(v == u for v, _ in p) for p, m in E["Q"].items()) % 3 == 0
               for u in SITES)
    next_id = [[states.index(M[s][b]) for b in SITES] for s in states]
    path_id = [[PATHS.index(R[s, b][0]) for b in SITES] for s in states]
    # Gauge h(START)=0. Verify all equations after solving.
    mat = [[Rat(j == 0) for j in range(size+3)]]
    for i in range(1, size):
        row = [4*(i == j)-next_id[i].count(j) for j in range(size)]
        row += [sum(d[p] for p in path_id[i]) for d in CHANGES]
        mat.append(list(map(Rat, row)))
    for j in range(size):
        pivot = mat[j][j]
        assert pivot
        mat[j] = [x/pivot for x in mat[j]]
        for i in range(size):
            if i != j and mat[i][j]:
                mat[i] = [x-mat[i][j]*y for x, y in zip(mat[i], mat[j])]
    for k, d in enumerate(CHANGES):
        h = [row[size+k] for row in mat]
        span = 0
        for i in range(size):
            scores = [d[p]+h[j]-h[i] for p, j in zip(path_id[i], next_id[i])]
            assert sum(scores) == 0
            span = max(span, max(scores)-min(scores))
        assert span == Rat(1578929197, 755159085)
        assert 27**2 * span**2 < 3200
        assert dot(d, BASE) == 0 and dot(d, d) == 8
    n = 10_800_000_000_000_000
    assert n*Rat(1, 1000)**2/1600 - 269*38 - 2 > 100000


def lower_log(a, b):
    # Return an integer <= GRID*ln(a/b) for a >= b > 0.
    def series(x, y):
        u, v = x-y, x+y
        assert 0 <= 3*u <= v
        return sum((2*GRID*u**k)//(k*v**k) for k in range(1, 46, 2))

    assert a >= b > 0
    k = 0
    while a >= 2*b:
        b *= 2
        k += 1
    return series(a, b) + k*series(2, 1)


def lower(edges, flow):
    out, incoming, paths = Counter(), Counter(), Counter()
    for (i, j, p), n in zip(edges, flow, strict=True):
        assert type(n) is int and n > 0
        out[i] += n
        incoming[j] += n
        paths[p] += n
    assert out == incoming
    expected = [50000*m + 703*sum(d) for m, d in zip(BASE, zip(*CHANGES))]
    assert all(paths[p] == n*10000000 for p, n in enumerate(expected))
    assert sum(flow) == 216*50000*10000000
    cost = sum(n*lower_log(out[i], n) for (i, _, _), n in zip(edges, flow))
    return Rat(cost, GRID*sum(flow))


def upper_exp(z):
    # exp(-z/UNIT) <= GRID / (rounded-down positive Taylor sum).
    assert z >= 0
    acc = GRID
    for k in range(60, 0, -1):
        acc = GRID + (acc*z)//(k*UNIT)
    return Rat(GRID, acc)


def upper(edges, witness, coord=None, threshold=0, sense=0):
    c, y, g = witness
    assert len(g) == 161 and len(y) == 51
    assert all(type(x) is int for x in [c, *y, *g])
    weights = Counter()
    for i, j, p in edges:
        weights[i] += upper_exp(c+g[i]-g[j]-y[p])
    assert len(weights) == 161 and max(weights.values()) <= 1
    # Target halfspace is sense*(t_coord - threshold) >= 0.
    slopes = [-dot(y, d) for d in CHANGES]
    result = 216*c - dot(y, BASE)
    for j, slope in enumerate(slopes):
        if j == coord:
            assert slope*sense < 0
            result += threshold*slope
        else:
            assert slope == 0
    return Rat(result, 216*UNIT)


def check():
    margins()
    _, edges = graph()
    small_check(edges)
    weighting()
    funding_bound()
    raw = decompress((HERE / "bounds.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == HASH
    flow, duals = json.loads(raw)
    assert len(duals) == 7
    lo = lower(edges, flow)
    hi = upper(edges, duals[0])
    print("Entropy per purchase between", float(lo), "and", float(hi))
    assert Rat("1.0900524616401") < lo <= hi < Rat("1.0900524616404")
    for j in range(3):
        below = upper(edges, duals[1+2*j], j, Rat("0.014"), -1)
        above = upper(edges, duals[2+2*j], j, Rat("0.0141"), 1)
        print("Coordinate", j, "excluded ceilings", float(below), float(above))
        assert max(below, above) < Rat("1.090052461625") < lo

    # Six excluded halfspaces. Euler counts lose at most (n+1)^(471+160).
    # exp(1)>2.7, exp(2)>6. The endpoint costs less than four nats.
    n = 100 * sum(flow)
    assert n == 10_800_000_000_000_000 and n+1 < Rat(27, 10)**38
    assert all(max(g)-min(g) < 4*UNIT for _, _, g in duals[1:])
    penalty = 631*38 + 4 + 2
    gap = lo - Rat("1.090052461625")
    assert n*gap - penalty > 100000
    print("At", n, "grants, outside fraction below exp(-100000)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
