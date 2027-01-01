"""Check same-path source news, two returns and the held intervals at 69."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "stamps.py"))
load = S["archived"]
ARMS = ("original", "parked", "replaced")


def clocks(books):
    """Trace the ancestors of each last receipt, independently of carried stamps."""
    # An issue inherits every report at the preceding local credit. Pair each
    # receipt with that payer prefix by contact and ordinal, including old news.
    outgoing = defaultdict(deque)
    payers = defaultdict(list)
    for name, (near, priority, word) in books.items():
        h = int(name)
        for x in bytes.fromhex(word):
            op = x & 7
            assert op < 6
            if op < 3:
                outgoing[h, near[op]].append((h, len(payers[h])))
            else:
                payers[h].append(priority[op-3])
    parents = {h: [outgoing[u, h].popleft() for u in row] for h, row in payers.items()}
    assert all(not q or v not in payers for (_, v), q in outgoing.items())
    result = defaultdict(Counter)
    for h in parents:
        latest = result[h]
        stack = [(h, len(parents[h]))]
        while stack:
            u, j = stack.pop()
            if j > latest[u]:
                stack.extend(parents[u][latest[u]:j])
                latest[u] = j
    assert result == S["opening"](books, {}, 6452)
    return result


def visits(path, start, who, reporters):
    """Counts at arrival, with inherited values at every relay."""
    n = Counter()
    carried = Counter()
    for j, u in enumerate(path):
        if j:
            n[u] += 1
        for v in reporters:
            carried[v] = max(carried[v], start[u][v])
            if v == u:
                carried[v] = start[v][v] + n[v]
        if u == who and j:
            yield [start[u][u]+n[u], *(carried[v] for v in reporters)]


def paths():
    # Recheck the balance and assemble independently matched routes on all 504 probes.
    S["BASE"]["measured"]()
    old = load(S["BANK"] / "books.json.gz")["cuts"]["at25"]
    past = load(HERE / "past.json.gz")
    data = load(HERE / "census.json.gz")
    extra = load(HERE / "visits.json.gz")
    roster = {int(k): v for k, v in data["roster"].items()}
    trials = data["trials"]
    books = {a: past["at25/"+a] for a in ARMS}
    starts = {a: clocks(books[a]) for a in ARMS}
    assert trials["original"] == trials["replaced"] and extra["original"] == extra["replaced"]
    assert books["original"] == books["replaced"]
    buyers = set.intersection(*(set(d) for d in books.values()))
    assert len(buyers) == 168 and all(set(row) == buyers for row in trials.values())
    matched, price = {}, {}
    for arm in ARMS:
        price[arm] = S["price"](old[arm])
        assert price[arm] == (3 if arm == "parked" else 2)
        assert starts[arm][25][25] == 115
        assert starts[arm][12][25] == 111 + price[arm]
    for name in buyers:
        h = int(name)
        routes = []
        for arm in ARMS:
            case = trials[arm][name]
            assert case["purchase"] == [h, len(books[arm][name][2])//2, 1]
            words = {u: bytes(x & 7 for x in bytes.fromhex(w)).hex()
                     for u, w in case["books"].items()}
            route, _ = S["SOURCE"]["ROUTE"](h, words, roster, 6452)
            routes.append(route)
        if routes[0] == routes[1]:
            assert routes[2] == routes[0]
            matched[h] = routes[0]
    assert len(matched) == 106
    homes = set().union(*(set(p) for p in matched.values()))
    assert len(homes) == 166 and 25 not in homes
    for h in homes:
        assert books["original"].get(str(h)) == books["parked"].get(str(h))
        a, b = (starts[arm][h] for arm in ARMS[:2])
        diff = {v for v in a.keys() | b.keys() if a[v] != b[v]}
        if h in (5, 27):
            assert diff == {25} and (a[25], b[25]) == (113, 114)
        else:
            assert not diff and a[25] <= 110
    groups = Counter(tuple(sorted({5, 27} & set(p))) for p in matched.values())
    assert groups == {(): 78, (5,): 10, (27,): 17, (5, 27): 1}
    loops, collisions = {}, {}
    for h, path in matched.items():
        if 5 in path or 27 not in path:
            continue
        r0, r1, r2 = (j for j, u in enumerate(path) if u == 46)
        assert path[r0-1:r1+2] == [71, 46, 31, 46, 27]
        assert path[r2-1:r2+2] == [27, 46, 71]
        assert path.count(27) == 2
        loops[h] = path[r1:r2+1]
        for arm in ARMS:
            case = trials[arm][str(h)]
            word = extra[arm][str(h)].get("46", case["books"]["46"])
            assert word == ("cdc9cccacbc8" if h == 137 else "0d090c0a0b08")
            stamps = list(visits(path, starts[arm], 46, (0, 25)))
            assert stamps == case["readings"]["46"] == [
                [90, 153, 110], [91, 153, 110], [92, 156, 111+price[arm]]]
            col = tuple(row[1] for row in visits(path, starts[arm], 46, (131,)))
            if h in (131, 178):
                assert col == ((23, 23, 25) if h == 131 else (22, 22, 26))
            collisions.setdefault(col, set()).add(r2-r1)
            if h == 178:
                assert [row[0] for row in visits(path, starts[arm], 69, ())] == [47, 48, 49]
                assert [j for j, u in enumerate(loops[h]) if u == 69] == [3, 39, 45]
    assert any(len(v) > 1 for v in collisions.values())
    assert len(loops) == 17 and len(set(map(tuple, loops.values()))) == 11
    print("106 unchanged probe paths. Visits to 5 alone, 27 alone, both, neither:",
          *(groups[k] for k in ((5,), (27,), (5, 27), ())))
    print("46's second return lengths:", sorted({len(p)-1 for p in loops.values()}))
    return loops


def terms(path, symmetric, start=0, stop=None, previous=31):
    # Each step starts at receipt, including the turn before the first flight.
    out = Counter()
    for i in range(start, len(path)-1 if stop is None else stop):
        u, v = path[i:i+2]
        turn = (path[i-1] if i else previous, u, v)
        out[u, v] += 1
        out[min(turn, turn[::-1]) if symmetric else turn] += 1
    return out


def combine(*parts):
    out = Counter()
    for k, vec in parts:
        out.update({name: k*n for name, n in vec.items()})
    return out


def floor(vec):
    assert min(vec.values()) >= 0
    return sum(n for name, n in vec.items() if len(name) == 2)


def proof(loops):
    # The detour occurs just where a single turn would take place.
    short, long = loops[131], loops[178]
    assert long[:12] + long[36:] == short and long[11] == long[35] == 131
    assert short[10:13] == [168, 131, 96]
    for symmetric in (False, True):
        a, b, c = (terms(loops[h], symmetric) for h in (178, 174, 131))
        i, j = (terms(long, symmetric, u, v) for u, v in ((3, 39), (39, 45)))
        if symmetric:
            total = combine((4, a), (-2, b), (-1, c))
            first = combine((1, i), (1, a), (-1, b))
            second = combine((1, j), (2, a), (-1, b), (-1, c))
        else:
            total, first, second = a, i, j
        d, x, y = map(floor, (total, first, second))
        assert (d, x, y) == ((84, 42, 36) if symmetric else (48, 36, 6))
        assert floor(combine((1, total), (-1, first))) == d-x
        assert floor(combine((1, total), (-1, second))) == d-y

        # Explicit controls at the minima and on making the credits at 69 equal.
        if symmetric:
            waits = {(96,131,168): 30, (215,264,215): 2, (135,100,135): 6,
                     (44,69,96): 64, (170,135,170): 10, (135,174,219): 6,
                     (98,133,98): 4, (174,143,174): 4, (170,215,170): 6,
                     (131,170,135): 8}
            common = (69,98,133)
        else:
            waits = {(98,133,98): 32, (168,131,96): 24, (174,143,174): 4,
                     (170,215,170): 6, (215,264,215): 2, (133,168,133): 28,
                     (170,135,170): 4, (219,174,135): 6, (131,170,135): 8,
                     (135,170,131): 8}
            common = (133,98,69)
        for extra in (0, x-y):
            waits[common] = extra
            waits[46,31,46] = d+extra-2

            def cost(vec):
                return sum(n*(1 if len(k) == 2 else waits.get(k, 0)) for k, n in vec.items())

            assert {cost(terms(p, symmetric)) for p in loops.values()} == {d+extra}
            assert cost(terms([46,31,46], symmetric, previous=71)) == d+extra
            assert cost(i) == x and cost(j) == y+extra
            print("Reversal symmetry required:", symmetric, "46 duration:", d+extra,
                  "69 interval ratio:", Q(cost(i), cost(j)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    proof(paths())
