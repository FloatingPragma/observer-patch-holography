"""Check two replies, fixed transfer times and the remaining local clock offsets."""
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "span_check.py"))
P, IDS = C["P"], C["IDS"]
NEAR = dict(zip(IDS, P["NEAR"], strict=True))
W, L, F = 38, 23, 40
PERIOD = 5000


def parse(row, raw):
    priority = P["slots"](True)
    priority[L] = row
    books = dict(zip(IDS, map(bytes.fromhex, raw), strict=True))
    incoming, outgoing = defaultdict(list), defaultdict(list)
    receipts = defaultdict(list)
    for u, word in books.items():
        for j, d in enumerate(word, 1):
            if d < 3:
                v = NEAR[u][d]
                if v != 42:
                    outgoing[u, v].append((u, j))
                continue
            incoming[priority[u][d-3], u].append((u, j))
            receipts[u].append((u, j))
    assert incoming.keys() == outgoing.keys()
    payer = {}
    for edge, charges in incoming.items():
        for dst, src in zip(charges, outgoing[edge], strict=True):
            payer[dst] = src
    return books, receipts, payer


def contacts(row, n, b, receipts, payer):
    clock = receipts[W]
    # One-based local entries. F precedes W iff L's seventh payer is F.
    r = int(row.index(F) < row.index(W))
    t = int(row.index(F) < row.index(10))
    assert (payer[receipts[L][6]][0] == F) == bool(r)
    assert (payer[receipts[L][2]][0] == F) == bool(t)
    assert [receipts[L][j-1] for j in (10, 14)] == [(L, 18), (L, 27)]
    assert [(payer[v][1], j) for j, v in enumerate(clock, 1)
            if payer[v][0] == L][:5] == [(7, 1), (12, 2), (19, 4), (24, 5), (30, 7)]
    assert clock[5:7] == [(W, 10), (W, 12)]
    assert payer[L, 27+r] == (W, 11)
    assert payer[F, 35] == (L, 26) and payer[L, 28-r] == (F, 37)
    first = (3, 5, 13+r, 15, 21, 23, 18-t, 19, 6)
    last = (34+6*n, 35+6*n, 61+r+12*n, 63+12*n, 71+14*n,
            73+14*n, 65+12*n, 66+12*n, 36+6*n)
    waits = []
    for k, span in ((3, first), (15+3*n, last)):
        nodes = tuple(zip((W,W,L,L,F,F,L,L,W), span, strict=True))
        assert clock[k-1:k+1] == [nodes[0], nodes[-1]]
        assert all(payer[d] == s for s,d in zip(nodes[1::2], nodes[2::2], strict=True))
        words = []
        for (u,j),(v,m) in zip(nodes[:-1:2], nodes[1::2], strict=True):
            assert u == v and j < m
            words.append(b[u][j:m])
        waits.append(tuple(words))
    x, y = waits
    assert x[0] == bytes((2,0)) and y[0] == bytes((0,))
    assert x[1:3] == y[1:3] and x[2] == bytes((1,2))
    assert x[3][-1:] == y[3] == bytes((2,)) and len(x[3]) == 1+t
    if t:
        assert x[3][0] == 3+row.index(10)
    return bool(r)


def verify(books, clock, payer, f_first):
    # A variable per issue. Its matched receipt is that variable plus
    # the corresponding delay. Offsets 0 to 4 mean zero, a, f, e, W-L.
    index, kind = {}, {}
    for u, word in books.items():
        for j, code in enumerate(word, 1):
            if code < 3:
                index[u, j] = len(index)
                kind[u, j] = 0
    size = len(index)
    for dst, src in payer.items():
        pair = src[0], dst[0]
        index[dst] = index[src]
        kind[dst] = 4 if set(pair) == {W, L} else 1 if W in pair else 2 if F in pair else 3
    # Acyclicity is checked on these actual books.
    graph = [[] for _ in range(size)]
    degree = [0]*size
    for u, word in books.items():
        for j in range(1, len(word)):
            x, y = (u, j), (u, j+1)
            graph[index[x]].append((index[y], kind[x], kind[y]))
            degree[index[y]] += 1
    queue = deque(j for j, d in enumerate(degree) if not d)
    order = []
    while queue:
        j = queue.popleft()
        order.append(j)
        for k, _, _ in graph[j]:
            degree[k] -= 1
            if not degree[k]:
                queue.append(k)
    assert len(order) == size
    events = {u: [(index[u, j], kind[u, j]) for j in range(1,len(word)+1)]
              for u,word in books.items()}

    def fit(a, f, e, slack, u, v, unit=PERIOD, wl=None):
        delay = (0, a, f, e, a if wl is None else wl)
        wanted = {node: i*unit for i, node in enumerate(clock, 1)}
        if wl is not None:
            assert u is None and v is None
        if u is not None:
            wanted[L, 18] = 4*PERIOD-a-u
            wanted[L, 27] = 5*PERIOD-a+v
        fixed = {index[node]: value-delay[kind[node]] for node,value in wanted.items()}
        assert len(fixed) == len(wanted)
        value = [-(size+1)*(unit+slack)]*size
        for j in order:
            if j in fixed:
                assert value[j] <= fixed[j]
                value[j] = fixed[j]
            for k, c, d in graph[j]:
                candidate = value[j]+delay[c]-delay[d]+slack
                if candidate > value[k]:
                    value[k] = candidate
        dates = {h: [value[j]+delay[k] for j,k in rows] for h,rows in events.items()}
        for row in dates.values():
            assert all(x+slack <= y for x,y in zip(row,row[1:]))
        for (h,j), (w,k) in payer.items():
            assert dates[h][j-1]-dates[w][k-1] == delay[kind[h,j]]
        for (h,j), wanted_date in wanted.items():
            assert dates[h][j-1] == wanted_date
        if u is not None:
            assert dates[L][18]-dates[L][17] == u
            assert dates[L][26]-dates[L][23] == v
            assert dates[L][26]-dates[L][17] == PERIOD+u+v
        return dates

    # The weak closures of the flight simplex and the two local brackets.
    for a, f in ((0,0), (PERIOD//2,0), (0,PERIOD//2)):
        hi = PERIOD-2*a-2*f
        lo = 2*f if f_first else PERIOD+2*a
        for u,v in product({0,hi}, {lo,2*PERIOD}):
            fit(a, f, 0, 0, u, v)
    # Strict interior. This also realizes a common delay. One point
    # on the diagonal's upper boundary checks the common-delay range.
    centre = fit(1000, 1000, 1000, 1, 500, 6000 if f_first else 8500)
    fit(1250, 1250, 1250, 0, None, None)
    separate(books, payer, centre)
    collapsed = fit(1000, 1000, 0, 2, 500, 6000 if f_first else 8500)
    line_control(payer, collapsed)
    tight = fit(40000, 40000, 40000, 1, None, None, unit=200000, wl=40010)
    narrow_offsets(books, payer, tight, clock)

    # Each transformed assignment has scale 20000. Receipt gaps and
    # issue gaps are preserved separately at each of the eight workers.
    for alpha, beta in product((-1, 1), repeat=2):
        dates = {}
        for home, word in books.items():
            shift = {W: (-2*alpha, 0),
                     F: (-alpha-beta, -alpha+beta)}.get(home, (-alpha, -alpha))
            local = [4*t + shift[int(code >= 3)]
                     for t, code in zip(centre[home], word, strict=True)]
            assert all(a < b for a,b in zip(local,local[1:]))
            dates[home] = local
        for (h,j), (w,k) in payer.items():
            delay = alpha if W in (h,w) else beta if F in (h,w) else 0
            assert dates[h][j-1] - dates[w][k-1] == 4000+delay
        def gap(h, i, j):
            return dates[h][j-1]-dates[h][i-1]
        inside = {src: dst for dst,src in payer.items()}
        i = inside[W,5][1]
        j = inside[F,23][1]
        assert gap(W,3,6)-gap(W,3,5)-gap(L,i,19) == 8000+2*alpha
        assert gap(L,15,j)-gap(F,21,23) == 8000+2*beta
        assert gap(L,18,27) == 4*(centre[L][26]-centre[L][17])
    return tight


CYCLE = (38, 23, 10, 3, 8, 21)
RING = tuple(zip(CYCLE, CYCLE[1:] + CYCLE[:1]))
LINKS = RING + ((23, 40), (8, 19))
DIRECTED = set(LINKS) | {(v, u) for u, v in LINKS}


def separate(books, payer, centre):
    # Construct comparison clocks with 20000 units per W tick.
    # Read each of the two lists at a home relative to its own first entry.
    use = Counter((src[0], dst[0]) for dst, src in payer.items())
    assert set(use) == DIRECTED and min(use.values()) >= 5
    origin = {u: tuple(next(i for i, code in enumerate(word) if (code >= 3) == kind)
                       for kind in (False, True)) for u, word in books.items()}

    def test(shifts, extra):
        dates = {u: [4*t + (shifts[u] if d >= 3 else -shifts[u])
                     for t, d in zip(centre[u], word, strict=True)]
                 for u, word in books.items()}
        for (v, _), (u, j) in payer.items():
            dates[u][j-1] -= extra[u, v]
        for values in dates.values():
            assert all(i < j for i, j in zip(values, values[1:]))
        if not extra:
            for u, word in books.items():
                for i, code in enumerate(word):
                    j = origin[u][int(code >= 3)]
                    assert dates[u][i]-dates[u][j] == 4*(centre[u][i]-centre[u][j])
        gap = {u: dates[u][j]-dates[u][i] for u, (i, j) in origin.items()}
        delta = {}
        for (v, k), (u, j) in payer.items():
            sent = dates[u][j-1] - dates[u][origin[u][0]]
            received = dates[v][k-1] - dates[v][origin[v][1]]
            assert delta.setdefault((u, v), received-sent) == received-sent
            flight = dates[v][k-1] - dates[u][j-1]
            assert flight == 4000 + shifts[u] + shifts[v] + extra[u, v]
        swing = sum(delta[u, v] - delta[v, u] for u, v in RING)
        alt = 0
        sums = []
        for i, (u, v) in enumerate(LINKS):
            raw = delta[u, v] + delta[v, u]
            if i < 6:
                alt += (-1)**i * raw
            sums.append(raw + gap[u] + gap[v])
        return swing, alt, tuple(sums)

    base = test(Counter(), Counter())
    assert base == (0, 0, (8000,)*8)
    # One local mixed interval omitted. Its incident round trips move.
    for h in IDS:
        result = test(Counter({h: 1}), Counter())
        assert result[:2] == (0, 0)
        assert result[2] == tuple(8000+2*(h in edge) for edge in LINKS)
    # A one-way delay and a reciprocal one. The two cycle readings differ.
    d = Counter({(38, 23): 1})
    assert test(Counter(), d)[:2] == (1, 1)
    d[23, 38] = 1
    circ, alt, sums = test(Counter(), d)
    assert (circ, alt) == (0, 2)
    assert sums == (8002,) + (8000,)*7
    # Without the mixed interval at 3, move its streams apart by one.
    # Positions in half units. Gaps before this move are at least three.
    pos = {38: 0, 23: -8002, 10: -2, 3: 7999, 8: 16000, 21: 8000,
           40: -16002, 19: 24000}
    assert len(set(pos.values())) == 8
    for (u, v), distance in zip(LINKS, sums, strict=True):
        assert abs(pos[u]-pos[v]) == distance + int(3 in (u, v))
    assert min(abs(sum(t*r for t, r in zip(signs, sums)))
               for signs in product((-1, 1), repeat=6)) == 2


def line_control(payer, collapsed):
    # The strict witness with all other links contracted extends to a line.
    pos = {W: -4000, L: 0, F: 4000, 21: 1, 8: 2, 3: 3, 10: 4, 19: 5}
    dates = {u: [4*t for t in row] for u, row in collapsed.items()}
    for (v, k), (u, j) in payer.items():
        value = dates[v][k-1] - abs(pos[u]-pos[v])
        assert 0 <= dates[u][j-1] - value <= 4
        dates[u][j-1] = value
    for row in dates.values():
        assert all(t < s for t, s in zip(row, row[1:]))
    for j in (18, 19, 24, 27):
        assert dates[L][j-1] == 4*collapsed[L][j-1]


def narrow_offsets(books, payer, dates, clock):
    # Same reciprocal lengths in units ten times smaller. Choose local
    # intervals whose two lists constrain each other by their interleaving.
    for u, j in ((38, 9), (10, 4), (3, 6)):
        assert NEAR[u][books[u][j-1]] == 42 and books[u][j] >= 3
        dates[u][j-1] = dates[u][j] - 1
    for (v, k), (u, j) in payer.items():
        delay = 40010 if {u, v} == {W, L} else 40000
        assert dates[v][k-1] - dates[u][j-1] == delay
    assert all(dates[u][j-1] == i*200000 for i, (u, j) in enumerate(clock, 1))
    for u, word in books.items():
        bounds = defaultdict(list)
        for i, (a, b) in enumerate(zip(word, word[1:])):
            duration = dates[u][i+1] - dates[u][i]
            assert duration >= 1
            if (a >= 3) != (b >= 3):
                bounds[a >= 3].append(duration)
        if u in CYCLE:
            assert min(bounds[False]) == min(bounds[True]) == 1
    lengths = (40010,) + (40000,)*5
    assert min(abs(sum(a*b for a, b in zip(signs, lengths)))
               for signs in product((-1, 1), repeat=6)) == 10 > len(lengths)


def check():
    booking = run_path(str(HERE / "booking.py"))
    booking["signs"]()
    matched = 0
    raw = decompress((HERE / "spans.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["SHA"]
    remaining = set(product(permutations((10,38,40)), (0,2,17,100), range(7)))
    totals = Counter()
    for row, n, a, cuts, words in json.loads(raw):
        row = tuple(row)
        remaining.remove((row,n,a))
        books, receipts, payer = parse(row, words)
        early = contacts(row, n, books, receipts, payer)
        tight = verify(books, receipts[W], payer, early)
        for p in (0, booking["U"]//2 - 1):
            matched += booking["line"](books, payer, tight, p)
        totals[early] += 1
    assert not remaining and totals == {False: 84, True: 84}
    print(matched, "ticket comparisons on two lines with endpoint delays")
    print("168 histories, two circuits, local brackets, static flight triangle")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
