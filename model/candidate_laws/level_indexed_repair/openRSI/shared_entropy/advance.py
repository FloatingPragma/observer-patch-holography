"""A prior payment at a leaf tests the weighting of the same later grants."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exits.py"))
A, D, F, V, Q, M, R, START, HOMES = (
    E[k] for k in ("A", "D", "F", "V", "Q", "M", "R", "START", "SITES")
)
CYCLE = (33, 7, 65)
OPEN = sorted(V["OPENINGS"])
DIGEST = "32fcb8158d6909e0214e5b28b197b6a68c72b2bb1a6ff21234afea5aa2598874"


def rotate(s, word):
    for b in word:
        s = M[s][b]
    return s


def outlets(c):
    return tuple(i for i, v in enumerate(F["PANEL"]["doors"][str(c)]) if v == 640)


def read(hist, c=33):
    i = CYCLE[(CYCLE.index(c)+1) % 3]
    j = CYCLE[CYCLE.index(c)-1]
    e = i, outlets(i)[0]
    buyer, _, work = D["margins"](hist)
    return buyer[j, e], work[e, j]


def reserved_pair(flip, a=(0, 0, 1, 0), u=65, v=7):
    # One coverage of all 216 transitions. Interchange two disjoint
    # purchases at 0010. After one earlier grant at 33 they can interact.
    drop = {(a, u), (M[a][u], v)}
    graph = defaultdict(list)
    for s, b in product(OPEN, HOMES):
        if (s, b) not in drop:
            graph[s].append((M[s][b], (b,)))
    graph[a].append((rotate(a, (u, v)), (v, u) if flip else (u, v)))
    stack, arcs, tour = [START], [], []
    while stack:
        if graph[stack[-1]]:
            t, block = graph[stack[-1]].pop()
            stack.append(t)
            arcs.append(block)
        else:
            stack.pop()
            if arcs:
                tour.append(arcs.pop())
    assert not any(graph.values())
    return [u for block in reversed(tour) for u in block]


def plans():
    for sign, seq in E["plans"]():
        for flip in (0, 1):
            yield sign, flip, reserved_pair(flip) + seq


def acquire():
    bank = run_path(str(E["EX"] / "acquire.py"))["BANK"]
    warm = list(bank["F"]["WARM"])
    assert warm == [7, 7, 33, 33, 65, 65]
    data = [bank["acquire"](warm + [33]*n + seq + seq)
            for _, _, seq in plans() for n in range(3)]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def observe(bank, seq, n):
    # Known prefix on each observer's own clock. The n extra issues
    # at 33 go directly to 640. Decode paths before consulting lab cuts.
    reader = A["P"]["PASS"]
    r = reader["LOC"]["R"]
    warm = r["book"](r["WARM"])
    data = []
    for u, prefix, word in zip(HOMES, warm["books"], bank["books"], strict=True):
        if u == 33:
            prefix += bytes(range(n)).hex()
        assert word.startswith(prefix)
        tape = word[len(prefix):]
        half = len(tape)//2
        assert half % 2 == 0 and tape[:half] == tape[half:]
        data.append(tape[:half])
        ticks = sum(k >= 3 for k in bytes.fromhex(tape[:half]))
        assert ticks == (216 if u == 0 else 108)
    hist = Counter(reader["read_paths"](F["PANEL"], data).values())
    assert len(hist) == 51 and sum(hist.values()) == len(seq) == 432

    # Reconstruct survey and cuts to check the preparation separately.
    survey = r["book"](r["WARM"] + tuple(HOMES.index(u) for u in [33]*n + seq + seq))
    assert all(survey[k] == bank[k] for k in ("books", "collector", "cuts", "funding"))
    s = initial = rotate(START, [33]*n)
    expected = Counter()
    for u in seq:
        expected[R[s, u][0]] += 1
        s = M[s][u]
    assert s == initial and hist == expected
    return hist, tuple(data)


def path_total(hist, homes, outlet):
    return sum(count for p, count in hist.items()
               if tuple(u for u, _ in p) == homes and p[-1][1] == outlet)


def forecast(hist, c, n):
    i = CYCLE[(CYCLE.index(c)+1) % 3]
    j = CYCLE[CYCLE.index(c)-1]
    first, second = outlets(c)
    if n == 1:
        return sum(path_total(hist, prefix + (i, 0, j, 0, c), second)
                   for prefix in ((), (0,)))
    assert n == 2
    return sum(path_total(hist, prefix + (i, 0, j, 0, c), first)
               for prefix in ((), (0, c, 0)))


def theorem():
    # All opening and buyer pairs. The shifted grant commutes through
    # any prefix before this buyer, even when routes change along the way.
    assert len(OPEN) == 54 and START in OPEN
    for u in HOMES:
        assert {M[s][u] for s in OPEN} == set(OPEN)
    for s, u, v in product(OPEN, HOMES, HOMES):
        assert M[M[s][u]][v] == M[M[s][v]][u]
    for c, d in zip((33, 65, 7), E["directions"](), strict=True):
        for n in (1, 2):
            for s, u in product(OPEN, HOMES):
                p = R[s, u][0]
                q = R[rotate(s, (c,)*n), u][0]
                buyers, issues = read(Counter([q]), c)
                assert issues-buyers == forecast(Counter([p]), c, n)
            assert read(Q, c) == (3, 5) and forecast(Q, c, n) == 2
            for sign in (-1, 1):
                arm = Counter({p: Q[p]+sign*v for p, v in zip(E["PATHS"], d)})
                assert forecast(arm, c, n) == 2+(3-2*n)*sign


def records(seq, n=0):
    s = initial = rotate(START, [33]*n)
    rows = []
    for b in seq:
        rows.append((s, b, R[s, b][0]))
        s = M[s][b]
    assert s == initial
    return rows


def histogram(seq, n=0):
    return Counter(p for _, _, p in records(seq, n))


def cells(h):
    return Counter({(j, key): value for j, tab in enumerate(D["margins"](h))
                    for key, value in tab.items()})


def single_cell(n):
    # Base and plus differ on the old target. For each new single cell,
    # compensate any change by exchanging disjoint old purchases.
    seq = {s: w for s, w in E["plans"]()}
    baseline = cells(histogram(seq[0], n))
    plus = cells(histogram(seq[1], n))
    assert len(baseline) == 64
    diff = {k: plus[k]-baseline[k] for k in baseline if plus[k] != baseline[k]}
    assert len(diff) == (9 if n == 1 else 14)
    assert max(map(abs, diff.values())) <= 3
    control = {}
    for s, a, b in product(OPEN, HOMES, HOMES):
        if {u for u, _ in R[s, a][0]} & {u for u, _ in R[s, b][0]}:
            continue
        t = rotate(s, [33]*n)

        def two(u, v):
            return cells(Counter([R[t, u][0], R[M[t][u], v][0]]))

        left, right = two(a, b), two(b, a)
        keys = [k for k in diff if k not in control and right[k]-left[k] == 1]
        if not keys:
            continue
        w, v = (reserved_pair(f, s, a, b) for f in (0, 1))
        assert histogram(w) == histogram(v) == Q
        assert A["books"](records(w)) == A["books"](records(v))
        for k in keys:
            control[k] = w, v
    assert set(control) == set(diff)
    for k in baseline:
        x, y = seq[0].copy(), seq[1].copy()
        change = diff.get(k, 0)
        if change:
            w, v = control[k]
            if change < 0:
                w, v = v, w
            x += v*abs(change)
            y += w*abs(change)
        for word in (x, y):
            word.extend(seq[0]*(4-len(word)//216))
            assert len(word) == 864
        assert cells(histogram(x, n))[k] == cells(histogram(y, n))[k]
        hx, hy = histogram(x), histogram(y)
        assert min(hy.values()) >= 3 and len(hy) == 51
        assert cells(hx) == cells(hy) and hx == Counter({p: 4*m for p, m in Q.items()})
        assert path_total(hx, (7, 0, 65, 0, 33), 1) == 4
        assert path_total(hy, (7, 0, 65, 0, 33), 1) == 5
    print("Single cells excluded", len(baseline), "with", n, "early grants")


def verify():
    theorem()
    for n in (1, 2):
        single_cell(n)
    target = HERE / "advance.json.gz"
    if sys.argv[1:]:
        raw = acquire()
        print(sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not target.exists():
            with target.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert raw == decompress(target.read_bytes())
    raw = decompress(target.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    banks = json.loads(raw)
    assert len(banks) == 18
    books = {}
    for k, (sign, flip, seq) in enumerate(plans()):
        for n in range(3):
            hist, books[sign, flip, n] = observe(banks[3*k+n], seq, n)
            buyer, work = read(hist)
            if n == 0:
                original = hist
                ref = Counter({p: 2*m for p, m in Q.items()})
                assert D["margins"](hist) == D["margins"](ref)
                assert (buyer, work) == (6, 10)
                assert path_total(hist, (7, 0, 65, 0, 33), 1) == 2+sign
            else:
                assert work-buyer == forecast(original, 33, n)
                assert (buyer, work) == (6-flip, 10-flip+(3-2*n)*sign)
            print(sign, flip, n, buyer, work)
    for sign in (0, 1, -1):
        assert books[sign, 0, 0] == books[sign, 1, 0]
        for n in (1, 2):
            assert books[sign, 0, n] != books[sign, 1, n]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record writes only a missing archive.")
    verify()
