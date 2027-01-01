"""Check local turns, 56's entrance clock and 64's selection on native books."""

from collections import Counter, deque
import gzip
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "9eb8b2ca8fe97be23ca6eb7c6c895903fef58e6f56ca34ab97a81597430abd9f"
WORKERS = [38, 37, 35, 33, 56, 100, 0, 7, 96, 129, 64, 134]
FEED = [45, 46, 43, 58]
X = 136
BURN = 4096
CONTACTS = {
    38: (35, 37, 33),
    37: (X, 38, X),
    35: (56, 38, 100),
    33: (96, 38, 0),
    56: (45, X, 35),
    100: (35, X, X),
    0: (33, 7, X),
    7: (X, X, 0),
    96: (129, X, 33),
    129: (64, 134, 96),
    64: (1, X, 129),
    134: (X, X, 129),
    1: (X, X, 64),
    45: (X, 46, 56),
    46: (43, 45, X),
    43: (58, 46, X),
    58: (X, X, 43),
}


def clearance():
    """Extend the four-worker feeder check to a trip lasting 25 lane services."""

    def cases(order):
        doors = {i: (i - 1, i + 1, -1)[::d] for i, d in enumerate(order, 1)}
        queue = deque((h, 0, c, 0) for h in product(range(3), repeat=3) for c in (0, 1))
        seen = set()
        while queue:
            state = queue.popleft()
            if state in seen:
                continue
            seen.add(state)
            h, a, c, age = state

            def sends(i, n):
                assert n <= 2
                return [doors[i][(h[i - 1] + j) % 3] for j in range(n)]

            near, far = sends(1, a), sends(3, c)
            b = (2 in near) + (2 in far)
            mid = sends(2, b)
            new = tuple((i + j) % 3 for i, j in zip(h, (a, b, c), strict=True))
            assert not (age and 0 in near)
            for tip in (0, 1):
                u, v = int(1 in mid), tip + (3 in mid)
                queue.append((new, u, v, 0))
                if age or 0 in near:
                    queue.append((new, u + 1, v, 0))
                    if age < 12:
                        queue.append((new, u, v, age + 1))
        return len(seen)

    assert Counter(cases(k) for k in product((-1, 1), repeat=3)) == {
        394: 2,
        409: 2,
        304: 2,
        319: 2,
    }


def periods(doors, root):
    """Period, replies per period and number of cycles, by local turns."""
    forks = {}

    def visit(u, parent):
        children = [v for v in doors[u] if v in doors and v != parent]
        assert len(children) <= 2
        arms = [visit(v, u) for v in children]
        (a, p, s), (b, q, t) = arms + [(1, 0, 1)] * (2 - len(arms))
        g = gcd(a, b)
        turns = a * b // g
        m = 3 * turns - (b // g) * p - (a // g) * q
        if len(children) == 2:
            forks[u] = (parent, children, a, b, p, q)
        return m, turns, s * t * g

    return visit(root, 45), forks


def turn_counts(issues, parent, children):
    """Only receipt and issue pairs at this worker, starting after paying parent."""
    i = next(j for j, (_, v) in enumerate(issues) if v == parent) + 1
    wheel = issues[i:] + issues[:i]
    assert len(wheel) % 3 == 0
    answers = []
    for j in range(0, len(wheel), 3):
        assert wheel[j + 2][1] == parent
        pair = {wheel[k][1]: int(wheel[k + 1][0] == wheel[k][1]) for k in (j, j + 1)}
        assert set(pair) == set(children)
        answers.append(tuple(pair[v] for v in children))
    return len(answers), *map(sum, zip(*answers, strict=True)), answers.count((1, 1))


def survey(cuts, doors, centre, neighbours):
    """Count the contacts and check the conditional door menu on the same cuts."""
    i = WORKERS.index(centre)
    indices = [WORKERS.index(u) for u in neighbours]
    counts = Counter()
    menu = {}
    for key in cuts:
        reports = tuple(key[j] for j in indices)
        unavailable = {
            u for u, d in zip(neighbours, reports, strict=True) if doors[u][d] == centre
        }
        v = doors[centre][key[i]]
        assert v not in unavailable
        if reports not in menu:
            menu[reports] = Counter({w: 0 for w in neighbours if w not in unavailable})
        menu[reports][v] += 1
        x, y, z = [u == v or u in unavailable for u in neighbours]
        counts[0] += x and y
        counts[1] += x and z
        counts[2] += y and z
        counts[3] += x and y and z
    assert all(len(set(t.values())) == 1 for t in menu.values())
    return tuple(counts[j] for j in range(4))


def trace(row):
    full = row["extended"]
    core = WORKERS + ([1] if full else [])
    ids = core + FEED
    assert ids == row["sites"]
    assert row["stock"] == [1] * (len(ids) - 1) + [14000001]
    incoming = dict(zip(ids, row["incoming"], strict=True))
    for u, near in zip(ids, row["doors"], strict=True):
        assert near == [v if v in ids else X for v in CONTACTS[u]]
        assert sorted(v for v in incoming[u] if v >= 0) == sorted(
            v for v in near if v != X
        )
        assert all(u % 2 != v % 2 for v in near if v != X)
    doors = dict(zip(core, row["doors"][:-4], strict=True))
    (n, backs, count), forks = periods(doors, 56)
    assert (n, backs, count) == ((284397, 111583, 1) if full else (18165, 7127, 6))
    tapes = {u: bytes.fromhex(w) for u, w in zip(core, row["words"], strict=True)}
    assert tapes[56].count(3 + incoming[56].index(45)) == 299397
    at = dict.fromkeys(core, 0)
    last = {u: (k - 1) % 3 for u, k in zip(core, row["first"][:-4], strict=True)}
    local = {u: [] for u in core}
    cuts, selected, contacts, answers = set(), Counter(), Counter(), Counter()
    for j in range(299397):
        keep = BURN <= j < BURN + n
        if j == BURN:
            assert min(at.values()) >= 4
            assert all(
                doors[v][last[v]] != u
                for u in core
                if (v := doors[u][last[u]]) in doors
            )
            start = last.copy()
        if j == BURN + n:
            assert last == start
        if keep:
            key = bytes(last.values())
            cuts.add(key)
            touch = doors[33][last[33]] == 96 or doors[96][last[96]] == 33
            contacts["all"] += touch
            if full:
                k = at[64]
                previous = [incoming[64][tapes[64][i] - 3] for i in (k - 4, k - 2)]
                take = 1 not in previous
                assert take == (last[1] != 2)
                answers[tuple(previous), take] += 1
                if take:
                    selected[key[:12]] += 1
                    contacts["selected"] += touch
                if last[1] == 0:
                    contacts["first"] += touch
                    contacts["one"] += 1
        prev, u, length = 45, 56, 0
        while u in doors:
            k = at[u]
            r, d = tapes[u][k : k + 2]
            assert r == 3 + incoming[u].index(prev) and d == (last[u] + 1) % 3
            last[u] = d
            at[u] += 2
            v = doors[u][d]
            if keep and u in forks:
                local[u].append((prev, v))
            prev, u = u, v
            length += 1
        assert u in (X, 45) and length <= 25
        if keep:
            contacts["returns"] += u == 45
    assert all(at[u] == len(tapes[u]) for u in core)
    assert len(cuts) == n and contacts["returns"] == backs
    if full:
        assert len(selected) == 108990 and set(selected.values()) == {2}
        assert contacts["one"] == 108990 and contacts["first"] == 65133
        assert contacts["selected"] == 130266
        assert len({(pair[-1], ok) for pair, ok in answers}) > len(
            {pair[-1] for pair, ok in answers}
        )
        for i, peers, ref in (
            (38, (37, 35, 33), (3754, 3838, 4194, 1974)),
            (33, (0, 96, 38), (3742, 3987, 4039, 1974)),
        ):
            assert survey(selected, doors, i, peers) == tuple(x * 9 for x in ref)
            assert (
                survey(cuts, doors, i, peers)
                == {
                    38: (88167, 90165, 98523, 46377),
                    33: (88023, 93663, 94989, 46449),
                }[i]
            )
    records = {}
    for u, (parent, pair, a, b, p, q) in forks.items():
        r, x, y, z = turn_counts(local[u], parent, pair)
        assert r % a == r % b == 0 and (a * x, b * y) == (p * r, q * r)
        assert (z * r == x * y) == (gcd(a, b) == 1)
        records[u] = (r, x, y, z)
    assert records == (
        {
            129: (1728, 648, 576, 216),
            33: (10152, 3960, 3807, 1485),
            38: (22689, 7563, 10152, 3384),
            35: (50352, 22689, 16784, 7563),
        }
        if full
        else {
            129: (108, 36, 36, 0),
            33: (648, 252, 243, 90),
            38: (1449, 483, 648, 216),
            35: (3216, 1449, 1072, 483),
        }
    )
    assert contacts["all"] == (170103 if full else 10785)
    return records, dict(contacts)


def check():
    clearance()
    raw = gzip.decompress((HERE / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    assert [(r["extended"], r["reverse"]) for r in rows] == list(
        product((True, False), (False, True))
    )
    first = None
    for row in rows:
        result = trace(row)
        print(row["extended"], row["reverse"], result)
        if row["reverse"]:
            assert result == first
        else:
            first = result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
