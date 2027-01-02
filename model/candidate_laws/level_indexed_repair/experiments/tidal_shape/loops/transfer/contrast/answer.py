"""An external clock for the split at 233, excluding its own payment prices."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "clocks.py"))
FORK = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/fork/check.py"))
HAND = LAB["HAND"]
add, reduce = HAND["add"], HAND["reduce"]
ROUND = LAB["ROUND"]
LINKS = (((186, 9), (233, 3)), ((186, 12), (233, 5)),
         ((233, 4), (186, 11)), ((233, 5), (186, 13)))
RETURN = (((186, 13), (145, 19)), ((145, 19), (186, 14)))


def archive():
    def read(path, digest):
        raw = decompress(path.read_bytes())
        assert sha256(raw).hexdigest() == digest
        return json.loads(raw)

    rows = read(HERE.parents[1] / "source.json.gz",
                "94771f254e68be2a7b9aab53bd2ebeee2f102cc73557afdb2c1bd34a26f0a463")
    records = read(HERE / "answer.json.gz",
                   "8d449b0c955ba86115177e61ef7286cf182580a37e7d932bbb2955614c64b9aa")
    buyers = sorted(LAB["TEST"]["BUYERS"])
    base = {f"{arm}/{p}/{n}/{g}" for arm in "AB" for p in (0, 1)
            for n in ("00", "01", "10", "02", "11", "20") for g in ("", "0-0")}
    pairs = {f"B/0/02/{i}-{j}" for i, j in combinations_with_replacement(buyers, 2)}
    new = {f"B/0/02/{i}-{j}-71" for i, j in combinations(buyers[:10], 2)}
    assert len(records) == 170 and records.keys() == base | pairs | new
    return rows, records, base, pairs, new


def panel(rows, key, case):
    arm, pr, dose, gifts = key.split("/")
    row = rows[LAB["LAB"]["SOURCE"][arm]]
    w, start, roster = FORK["decode"](row, case, int(pr))
    grants = {int(u): n for u, n in row["collar"]["grants"].items()}
    grants[46] -= 1
    grants[14] += 1
    if gifts:
        for u in map(int, gifts.split("-")):
            grants[u] += 1
    todo = {i: int(n) for i, n in enumerate(dose, 4) if int(n)}

    def react(v, i, _):
        return todo.pop(i, 0) if v == 233 else 0

    credit, stock, hand = ({u: x[j] for u, x in start.items()} for j in (0, 2, 3))
    FORK["audit"](case, roster, stock, hand, row["sink"], 1, grants, react, credit)
    assert not todo
    pred, rc, arrows = FORK["matches"](w, start, row["sink"])
    return w, pred, rc, {(rc[x], rc[y]) for x, y in arrows}


def past(panel, stop=(233, 6)):
    w, pred, rc, edges = panel
    cone = LAB["TEST"]["R"]["reached"](pred, rc[stop]) | {rc[stop]}
    return {(x, y) for x, y in edges if y in cone}


def price(w, rc, edges, signed):
    p, root, basis = HAND["forest"](w, edges, handling=signed)

    def gap(u, i, j):
        a, b = rc.get((u, i)), rc.get((u, j))
        if a not in p or root[a] != root.get(b):
            return None
        if signed and HAND["width"](w, a) != HAND["width"](w, b):
            return None
        f = add(p[b], p[a], -1)
        n, odd = divmod(sum(v for (_, j), v in f.items() if j >= 0), 2)
        assert not odd and n > 0
        return None if reduce(add(f, ROUND, -n), basis) else n

    return gap, basis


def possible(panel, movement=0):
    """Check all issue, receipt and delivery orders. No such dates enter the detector."""
    w, pred, rc, edges = panel
    path, root, _ = HAND["forest"](w, sorted(edges), handling=False)
    date = {x: 5000*sum(f.values()) for x, f in path.items()}
    if movement:
        date[rc[233, 4]] += movement

    # A shift of the local reading after a receipt from 280 changes only this close.
    def shift(x):
        return movement if x == rc[233, 4] else 0

    for x, y in edges:
        assert root[x] == root[y]
        assert date[y]-date[x] == 5000 + shift(y)-shift(x) > 0
    succ = defaultdict(list)
    for y, parents in pred.items():
        for x in parents:
            succ[x].append(y)
    return LAB["LAB"]["LAB"]["ordered"](pred, succ, date, root)


def split(panel, signed, stop=None):
    w, _, rc, edges = panel
    if stop:
        edges = past(panel, stop)
    p, root, basis = HAND["forest"](w, sorted(edges), handling=signed)
    a, b, c = [rc[233, i] for i in (3, 4, 5)]
    assert root[a] == root[b] == root[c]
    assert all(HAND["width"](w, x) == 1 for x in (a, b, c))
    k, g = (add(p[x], p[a], -1) for x in (b, c))
    m, n = (sum(v for (_, j), v in f.items() if j >= 0)//2 for f in (k, g))
    determined = not reduce(add(add({}, k, n), g, -m), basis)
    return (m, n) if determined else None

def score(panel):
    """Read the payments. Calibrate 186 using only arrows away from 233."""
    w, _, rc, edges = panel
    active = past(panel)
    assert all((rc[x], rc[y]) in edges for x, y in LINKS + RETURN)
    assert all((rc[x], rc[y]) in active for x, y in LINKS)
    for x, y in LINKS:
        assert HAND["width"](w, rc[x]) == HAND["width"](w, rc[y]) == 1
    assert [w[186][rc[186, i][1]][1] for i in (9, 11, 12, 13)] == [149, 233, 149, 233]
    outside = sorted((x, y) for x, y in active if 233 not in (x[0], y[0]))
    results = []
    for signed in (False, True):
        read, _ = price(w, rc, outside, signed)
        end = read(186, 11, 13)
        total = read(186, 9, 12)
        results.append((end, total))
    return tuple(results)


def circuit(panel, funded):
    w, _, rc, edges = panel
    j = 52 if funded else 51
    walk = [(81, 49), (112, 36), (149, 19), (186, 12), (233, 5), (186, 13),
            (145, 19), (186, 14), (149, 20), (112, 37), (81, j)]
    tour = [(rc[x], rc[y]) for x, y in zip(walk, walk[1:])]
    active = past(panel)
    assert set(tour) <= active
    gap, basis = price(w, rc, sorted(active-set(tour[4:])), False)
    assert gap(81, 49, j) == 5
    rt = FORK["rt"]
    for u, v in ((81, 112), (112, 149), (186, 145)):
        assert not reduce(add(rt(u, v), ROUND, -1), basis)
    a, b = rt(233, 186), rt(186, 149)
    total = add(a, b)
    _, basis = price(w, rc, sorted(active), False)
    assert not reduce(add(total, ROUND, -2), basis)
    _, full = price(w, rc, sorted(edges), False)
    assert all(reduce(add(q, ROUND, -1), full) for q in (a, b))
    for k, edge in enumerate(tour):
        _, relaxed = price(w, rc, sorted(edges-{edge}), False)
        assert bool(reduce(add(total, ROUND, -2), relaxed)) == (k != 0)


def baseline(key, data):
    w, _, rc, _ = data
    arm, _, dose, gifts = key.split("/")
    if sum(map(int, dose)) < 2:
        assert split(data, False) is None
        return
    n = 9 if gifts else 10
    robust = arm == "B" and n == 9
    assert score(data) == ((4, n), (4, n) if robust else (None, None))
    for signed in (False, True):
        expected = (n-4, n) if not signed or robust else None
        assert split(data, signed) == expected
        assert split(data, signed, (233, 6)) == expected
    assert split(data, False, (233, 5)) is None
    if dose == "02":
        circuit(data, bool(gifts))
    assert [j for j, entry in enumerate(w[233]) if entry == (1, 280)] == [rc[233, 4][1]]
    for delta in (-4500, 4500):
        times = possible(data, delta)
        a, b, c = [times[rc[233, i]] for i in (3, 4, 5)]
        assert c-a == n*10000 and b-a == (n-4)*10000+delta


def report():
    rows, records, base, pairs, new = archive()
    results = {}
    prefixes = {}
    for key, record in records.items():
        data = panel(rows, key, record)
        possible(data)
        if key in base:
            baseline(key, data)
        if key in pairs or key in new:
            results[key] = score(data)
        if key in new:
            w, _, rc, _ = data
            prefixes[key] = tuple(w[u][:rc[u, i][1]+1] for u, i in ((233, 5), (186, 13), (145, 19)))
    assert Counter(results[k][0] for k in new) == {
        (None, None): 15, (None, 8): 4, (None, 9): 5,
        (3, 8): 16, (3, 9): 1, (2, 8): 3, (2, 7): 1,
    }
    assert Counter(results[k][1] for k in new) == {
        (None, None): 32, (3, None): 7, (None, 8): 3, (None, 9): 3,
    }
    assert sum(all(results[k][0]) for k in pairs) == 43
    assert {k for k in pairs if all(results[k][1])} == {"B/0/02/0-0"}
    x, y = "B/0/02/5-31-71", "B/0/02/12-14-71"
    assert prefixes[x] == prefixes[y]
    assert results[x][0] == (2, 8) and results[y][0] == (3, 9)
    print("170 purchases. 45 forecast returns. 21 calibrated splits, none with both signed spans.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report()
