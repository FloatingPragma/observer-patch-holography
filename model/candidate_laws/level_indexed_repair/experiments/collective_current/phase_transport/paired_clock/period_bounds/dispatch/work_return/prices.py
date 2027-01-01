"""Date the direct (0,0) slow-probe comparison, then include every active book."""
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "design.py"))
X, Y = D["PAIRS"][0]
DIGEST = "1e7f4d0c88db52911e57f8c2d96a85abbcf36e1e51a7d2efdc03b4bc858d9d23"


def assay(panel, index, paid, flip):
    prep = panel["runs"][f"00-{index}-1"]
    trial = prep["free"][paid]
    books = {int(u): bytes.fromhex(w) for u, w in trial["words"].items()}
    # The restored purchases leave the base stocks. Read the next enabled
    # issue groups from these stocks and the ordinary service rule.
    stock = {u: panel["start"][str(u)][0] for u in books}
    stock[X] += 11
    for i in paid:
        stock[D["BUYERS"][int(i)-1]] += 1
    graph = {int(u): row for u, row in panel["graph"].items()}
    credit, debit, rank = Counter(), Counter(), Counter()
    times, edges, direct = defaultdict(list), [], {}
    g = 0
    receipts = {}
    while any(v > 1 for v in stock.values()):
        incoming = {}
        for u in stock:
            if stock[u] <= 1 or u % 2 != g % 2:
                continue
            for _ in range(min(3, stock[u]-1)):
                code = books[u][len(times[u])]
                assert code < 3
                stock[u] -= 1
                debit[u] += 1
                rank[u] += 1
                times[u].append((g, credit[u], rank[u]))
                v = graph[u][0][code]
                if v is not None:
                    slot = graph[v][1].index(u)
                    assert (v, slot) not in incoming
                    incoming[v, slot] = (u, credit[u], rank[u], debit[u])
        for v, slot in sorted(incoming):
            u, r, k, issue = incoming[v, slot]
            assert books[v][len(times[v])] == 3 + slot
            stock[v] += 1
            credit[v] += 1
            rank[v] = 0
            times[v].append((g+1, credit[v], 0))
            edges.append((u, v, k, credit[v]-r))
            receipts[v, credit[v]] = (u, issue)
            if {u, v} == {X, Y}:
                direct[u, credit[v]] = (g, r, k, issue)
        g += 1
    assert all(len(row) == len(times[u]) for u, row in books.items())

    marks = trial["marks"]
    base = []
    for u, old, seen in zip((X, Y), panel["initial"], marks, strict=True):
        before = bytes(old) + bytes.fromhex(prep["words"].get(str(u), ""))
        base.append(sum(op >= 3 for op in before))
        assert len(seen) == base[-1] + credit[u]

    def cross(i, n):
        values = [m-base[1-i] for m in marks[i][base[i]:]]
        return next(j for j, m in enumerate(values, 1) if m >= n)

    j, back = cross(1, 4), cross(0, 6)
    launch, x, i, send = direct[X, j]
    reply, y, k, answer = direct[Y, back]
    first = min(r for h, r, k in times[X] if h == reply+1 and not k)
    assert (j, x, y, first) == (6, 5, 7, 7+index)
    assert (i, send, k, answer) == (3, 15, 1, 7)
    assert reply-launch == 3+2*index
    assert times[X][20:23] == [(launch+2, 6, h) for h in (0, 1, 2)]
    assert receipts[Y, 7] == ((32676866, 3), (X, 18))[index]
    assert times[X][12:15] == [(launch-2, 3, h) for h in (4, 5, 6)]
    if not index:
        assert receipts[X, 8 if back == 7 else 7][0] == 32670751
    if index and flip:
        assert direct[X, 4][1:] == (3, 6, 12)
        assert direct[Y, 11][1:] == (10, 2, 10)
    return times, edges, back-first


def witness(times, edges, p, t):
    # p,t are tripled. The dates, origins and common flight are in sixths.
    z = {u: 0 for u in times}

    def local(g, r, k):
        return (p-t)*g + 2*t*r + 6*k

    for rows in times.values():
        for row in rows:
            assert all(a[0] <= b[0] for a, b in zip(row, row[1:]))
            stamps = [local(*q) for q in row]
            assert all(a < b for a, b in zip(stamps, stamps[1:]))
    bounds = [(u, v, 1 - local(1, delta, -k)) for u, v, k, delta in edges]
    for _ in range(len(z)):
        for u, v, bound in bounds:
            z[v] = max(z[v], z[u]+bound)
    assert all(z[v]-z[u] >= b for u, v, b in bounds)
    return z[Y]-z[X]


def check():
    raw = decompress((HERE / "returns.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    times, edges, offsets = defaultdict(list), [], []
    for label in D["LABELS"]:
        for flip in (0, 1):
            panel = data[f"{label}-{X}-{flip}"]
            for index, paid in enumerate(("1236", "1356")):
                rows, payments, b = assay(panel, index, paid, flip)
                for u, row in rows.items():
                    times[u].append(row)
                edges.extend(payments)
                offsets.append(b)
    assert (len(edges), len(times)) == (1876, 77)
    assert offsets == [0, 0, 1, 0]*2
    assert (X, Y, 6, 1) in edges and (Y, X, 2, 1) in edges
    assert witness(times, edges, 24, 1) == 12
    witness(times, edges, 27, 2)
    return len(edges), len(times), offsets


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Payments, addresses and preceding arrivals", check())
