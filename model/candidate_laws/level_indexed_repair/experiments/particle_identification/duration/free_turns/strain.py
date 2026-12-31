"""Exact interval bounds on the projected order of the two readers."""

from collections import defaultdict, deque
from fractions import Fraction
from graphlib import CycleError, TopologicalSorter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE / "read.py"))["load"]


def local(raw, outgoing, incoming):
    credit = 0
    send, receive = [], []
    for byte in bytes.fromhex(raw):
        op = byte % 8
        assert op < 6
        credit += op >= 3
        if op == outgoing:
            send.append(credit)
        elif op == incoming:
            receive.append(credit)
    return credit, send, receive


def pair(panel):
    def events(side):
        return local(side["words"], side["outgoing"], side["incoming"])

    n, a, b = events(panel["ada"])
    m, c, d = events(panel["bea"])
    # Direct constraints on positive receipt indices. A send before
    # the first credit supplies no earlier receipt at that payer.
    return (n, m, [(i, j) for i, j in zip(a, d, strict=True) if i],
            [(i, j) for i, j in zip(b, c, strict=True) if j])


def brackets(forward, reverse, k):
    """Strict lower bounds on P_B/P_A and its reciprocal for fixed periods."""
    lo, hi = (0, 1), (0, 1)
    for a, b in forward:
        for x, y in reverse:
            if a > x:
                assert b > y
                q, p = (a-x)//k, (b-y+k-1)//k
                if q*lo[1] > p*lo[0]:
                    lo = (q, p)
            if b < y:
                assert a < x
                q, p = (y-b)//k, (x-a+k-1)//k
                if q*hi[1] > p*hi[0]:
                    hi = (q, p)
    return Fraction(*lo), Fraction(*hi)


def constraints(books, k, widths, strict=0):
    """An edge u,v,w requires date[v] >= date[u] + w."""
    n, m, forward, reverse = books
    for a, b in forward:
        yield a-1, n+b-1, strict
    for x, y in reverse:
        yield n+y-1, x-1, strict
    for first, size, (small, large) in zip((0, n), (n, m), widths, strict=True):
        for i in range(first+1, first+size):
            yield i-1, i, strict
            if i-first >= k:
                yield i-k, i, small
                yield i, i-k, -large


def place(size, edges):
    """Produce a feasible order witness in integer units or reject."""
    out = [[] for _ in range(size)]
    for u, v, w in edges:
        out[u].append((v, w))
    dates = [0]*size
    pending = [True]*size
    queue = deque(range(size))
    ceiling = size*max(w for _, _, w in edges)
    while queue:
        u = queue.popleft()
        pending[u] = False
        for v, w in out[u]:
            d = dates[u]+w
            if dates[v] < d:
                # A feasible system admits longest paths without repeated vertices.
                assert d <= ceiling
                dates[v] = d
                if not pending[v]:
                    queue.append(v)
                    pending[v] = True
    assert all(dates[v] >= dates[u]+w for u, v, w in edges)
    return dates


def sharp(books, k, ratio):
    """Verify both sides of the claimed infimum, without numerical fitting."""
    high, low = Fraction(ratio).as_integer_ratio()
    assert high >= low > 0
    edges = list(constraints(books, k, [(low, high)]*2))
    t = place(books[0]+books[1], edges)
    if low == high:
        return
    tight = TopologicalSorter()
    for u, v, w in edges:
        if t[v] == t[u]+w:
            tight.add(v, u)
    try:
        tight.prepare()
    except CycleError as error:
        # A tight cycle with a backward span proves the lower bound.
        cycle = error.args[1]
        assert cycle[0] == cycle[-1]
        assert any(t[u] > t[v] for u, v in zip(cycle, cycle[1:]))
        return
    raise AssertionError("This ratio has no matching lower certificate")


def direct(data):
    # Claimed infima, verified afresh by potentials and tight cycles.
    claims = {
        0: (("2", "11/10"), ("3", "9/8"), ("2", "23/21")),
        1: (("3", "7/6"), ("3", "5/4"), ("100/99", "1")),
        2: (("3", "4/3"), ("3", "4/3"), ("2", "15/14")),
        3: (("3", "4/3"), ("3", "5/4"), ("2", "45/44")),
        202: (("2", "11/10"), ("2", "7/6"), ("2", "20/19")),
    }
    assert len(data) == 15
    for level, row in claims.items():
        for arm, (single, turn) in zip(("default", "doors", "priority"), row, strict=True):
            key = f"{level}/{arm}"
            books = pair(data[key])
            n, m, f, r = books
            sharp(books, 1, single)
            sharp(books, 3, turn)
            lo, hi = brackets(f, r, 3)
            if key == "202/default":
                assert (942, 933) in f and (903, 897) in r
                assert (1010, 998) in f and (1025, 1013) in r
                assert (lo, hi) == (Fraction(13, 12), 1)
            if key != "1/priority":
                assert lo*hi >= 1
                continue
            assert (lo, hi) == (Fraction(117, 118), 1)
            assert (3, 3) in r and (354, 357) in f
            # Strict interior point and weak endpoints. Interpolate.
            for a, b, eps in ((118, 117, 0), (1, 1, 0), (1930, 1920, 1)):
                edges = list(constraints(books, 3, [(a, a), (b, b)], eps))
                place(n+m, edges)


def project(books, reverse=False):
    """Transitive order projected onto receipts at 0 and 7, by signed ordinals."""
    pending = {u: deque(bytes.fromhex(books[u][2])) for u in books}
    sent = defaultdict(deque)
    last = {u: [0, 0] for u in books}
    reads = (0, 7)
    links = ([], [])
    order = sorted(books, reverse=reverse)
    while True:
        work = False
        for u in order:
            q = pending[u]
            while q:
                label, op = divmod(q[0], 8)
                if op < 3:
                    v = books[u][0][op]
                    if v in books:
                        sent[u, v].append((label, *last[u]))
                    else:
                        assert v == 160
                else:
                    v = books[u][1][op-3]
                    if not sent[v, u]:
                        break
                    tag, x, y = sent[v, u].popleft()
                    assert tag == label
                    last[u] = [max(last[u][0], x), max(last[u][1], y)]
                    if u in reads:
                        j = reads.index(u)
                        last[u][j] += 1
                        if last[u][1-j]:
                            links[1-j].append(tuple(last[u]))
                q.popleft()
                work = True
        if not work:
            break
    assert not any(pending.values()) and not any(sent.values())
    return last[0][0], last[7][1], *links


def transfer(books, u, v):
    out, inc, raw = books[u]
    _, send, _ = local(raw, out.index(v), 3+inc.index(v))
    out, inc, raw = books[v]
    _, _, receive = local(raw, out.index(u), 3+inc.index(u))
    return list(zip(send, receive, strict=True))


def relay(data):
    tables = LOAD("relays.json.gz", "2b873502a6f8ea0973772f5a2267020ea3f93c5642000d731d73fab56b6afdb7")
    assert set(tables) == {"default", "priority"}
    for mode, table in tables.items():
        direct_pair = data["1/"+mode]
        books = {int(h): row for h, row in table.items()}
        tape = b"".join(bytes.fromhex(books[h][2]) for h in sorted(books))
        assert len(books) == 158 and sha256(tape).hexdigest() == direct_pair["tape_hash"]
        for key in ("ada", "bea"):
            reader = direct_pair[key]
            assert books[reader["slot"]][2] == reader["words"]
        graph = project(books)
        assert graph == project(books, True)
        lo, hi = brackets(*graph[2:], 3)
        assert lo*hi >= 1
        if mode == "priority":
            sharp(graph, 3, "1")
            assert (lo, hi) == (1, 1)
            _, _, f, r = pair(direct_pair)
            assert (453, 457) in r and (3, 6) in f and (396, 399) in r
            assert (561, 565) not in f and (561, 565) in graph[2]
            # A different adjacent pair already excludes stationary rates.
            outward = [(a, b) for a, b in transfer(books, 0, 9) if a]
            back = [(b, a) for a, b in transfer(books, 9, 0) if a]
            assert brackets(outward, back, 3) == (Fraction(13, 12), 1)
            # Independent verification of the detour by five link ordinals.
            for u, v, ordinal, a, b in (
                (0, 9, 188, 561, 554), (9, 14, 186, 555, 551),
                (14, 13, 185, 551, 555), (13, 2, 187, 556, 563),
                (2, 7, 189, 563, 565),
            ):
                assert transfer(books, u, v)[ordinal-1] == (a, b)


def main():
    data = LOAD("traffic.json.gz", "d7cd4356c4e79f9a5c67f8052999cab5a9fad9f3e9a293f0555abdb7195dccf6")
    direct(data)
    relay(data)
    batch = LOAD("books.json.gz", "af97617e8e2e76d4f699e6a703757a44e5da69c69674e0e4e36a13d1ef95daeb")
    c = batch["1/1477"]["12"]
    homes = {int(h): [*row, c["shots"][0][h]] for h, row in c["chart"].items()}
    assert {(3, 3), (9, 9)} <= set(transfer(homes, 10, 29))
    assert (6, 6) in transfer(homes, 29, 10)
    print("Fourteen direct exclusions and one five-payment detour. All thirty spread bounds verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
