"""Can a common dating of *all* receipts survive two different reciprocal flight times?"""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def phases(words, early, uniform):
    # Half a comparison unit per integer. Each phase uses only the count
    # of local issues and the number of consecutive receipts through this one.
    for u, start, steps, count, j0 in (
            (16, 3+early, (-4, -2, 0), 87, 0),
            (7, 4, (6, 8, 10) if uniform else (7, 8, 9), 73, -1),
            (33, 5+early, (9, 11, 13) if uniform else (7, 10, 13), 86, 0)):
        w = bytes.fromhex(words[str(u)])
        i = start
        for j in range(j0, j0+count):
            assert w[i] == 3
            n = 0
            while w[i] >= 3:
                yield (u, i), 24*j+steps[n]
                i += 1
                n += 1
            assert u == 33 or n == 3
            assert sorted(w[i:i+3]) == [0, 1, 2]
            i += 3


def graph(row, roster, early, uniform=True, *, fixed=None, scale=1, flight_excess=None,
          watch=None):
    words = row["words"]
    marks = dict(phases(words, early, uniform)) if fixed is None else fixed
    keys, targets, edges, special = {}, {}, [], []
    seen = []
    for s, word in words.items():
        u = int(s)
        count = [0]*6
        prev = None
        for i, c in enumerate(bytes.fromhex(word)):
            count[c] += 1
            issue = int(c < 3)
            v = roster[s][1-issue][c % 3]
            t = (u, v) if issue else (v, u)
            x = keys.setdefault((*t, count[c]), len(keys))
            if watch is not None and u in watch:
                # Both ends get the same variable, dated at receipt.
                watch[u].append((x, v if issue else None))
            if x == len(edges):
                edges.append([])
                seen.append(0)
                special.append(int(t in ((16, 33), (33, 16))))
            assert not seen[x] & (1 << issue)
            seen[x] |= 1 << issue
            # Optional extra flight durations in the units of the fixed dates.
            extra = flight_excess.get(t, 0) if issue and flight_excess else 0
            if prev is not None:
                # Unknown = receipt date. To date a send subtract the flight.
                base = 4*scale*(issue-old) + extra - old_extra
                edges[prev].append((x, base, issue*special[x]-old*special[prev]))
            prev, old, old_extra = x, issue, extra
            if (u, i) in marks:
                assert not issue and x not in targets
                targets[x] = marks[u, i]
    assert seen.count(2) == row["loss"] and all(v in (2, 3) for v in seen)
    assert len(targets) == len(marks)
    indegree = [0]*len(edges)
    for links in edges:
        for y, _, _ in links:
            indegree[y] += 1
    order = [x for x, k in enumerate(indegree) if not k]
    for x in order:
        for y, _, _ in edges[x]:
            indegree[y] -= 1
            if not indegree[y]:
                order.append(y)
    assert len(order) == len(edges)
    return edges, order, targets


def solve(net, lo, hi, strict):
    edges, order, targets = net
    unit = len(edges)+1
    dates = [-unit*unit*20000]*len(edges)
    for x in order:
        if x in targets:
            t = targets[x]*unit
            if dates[x] > t:
                return False
            dates[x] = t
        for y, base, coeff in edges[x]:
            bound = dates[x]+unit*(base+coeff*(hi if coeff > 0 else lo))+int(strict)
            if bound > dates[y]:
                dates[y] = bound
    for x, links in enumerate(edges):
        for y, base, coeff in links:
            assert dates[y]-dates[x] >= unit*(base+coeff*lo)+int(strict)
            assert dates[y]-dates[x] >= unit*(base+coeff*hi)+int(strict)
    assert all(dates[x] == m*unit for x, m in targets.items())
    return True


def sign_test(row, early):
    # The slots that enter the sign comparison. Index local operations from one.
    words = {int(k): bytes.fromhex(v) for k, v in row["words"].items()}

    def link(u, i, c, v, k, r):
        assert words[u][i-1] == c and words[v][k-1] == r
        assert words[u][:i].count(c) == words[v][:k].count(r)

    shift = 1-early
    # Use the original four histories for these indices. Forks can move contacts.
    for j, pos in ((8, 51), (60, 341)):
        link(16, 8+6*j-shift, 1, 33, pos-shift, 3)
        link(16, 9+6*j-shift, 2, 7, 12+6*j, 4)
    link(18, 214, 0, 7, 211, 5)
    link(18, 215, 1, 35, 195, 3)
    link(52, 178, 1, 35, 196, 4)
    link(52, 179, 2, 33, 190-shift, 4)
    assert words[33][188-shift:190-shift] == bytes((3, 4))


def check():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    p, q = old.values()
    roster = p["roster"]
    assert roster == q["roster"]
    rows = []
    for early in (0, 1):
        k = "early-full" if early else "late-full"
        row = p["arms"][k]
        assert row["words"] == q["arms"][k]["words"]
        sign_test(row, early)
        rows.append((early, row))
    for name, digest in (("replies", R["DIGEST"]), ("middle", R["MIDDLE"])):
        a, b = R["load"](HERE / (name+".json.gz"), digest).values()
        assert a == b
        rows.extend((int(k[0]), v) for k, v in a["arms"].items())
    targets = contacts = 0
    for early, row in rows:
        for uniform in (True, False):
            net = graph(row, roster, early, uniform)
            # Inputs are twice the excess over two per flight on 16 <-> 33.
            L = 1 if uniform else -1
            assert solve(net, L, L+4, False)
            assert solve(net, L+1, L+3, True)
            if uniform:
                assert not solve(net, 0, 0, True)
                targets += len(net[2])
                contacts += len(net[0])-row["loss"]
            del net
    return len(rows), targets, contacts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
