"""Ordinary level-indexed service. Record local books, with no simulator times."""

from collections import deque
from dataclasses import replace
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "particle_identification/energy/recoil"))
import sphere as whole
from engine import PAIRS, Settlement, prepare

# Coordinates in one stencil. Each arm has two six-payment feeder paths.
ROADS = [
    [2042, 2037, 1994, 1999, 1996, 2009, 2014, 2013, 1988, 1827, 1848, 1855, 1850],
    [1850, 1845, 1890, 1895, 1892, 1917, 1918, 1915, 1908, 1867, 1882, 1887, 1884],
    [1884, 1861, 1954, 1959, 1956, 1981, 1982, 1979, 1972, 2019, 2040, 2047, 2042],
]
ARMS = [
    [2042, 2027, 2004, 2007, 2000, 1833, 2002, 1837],
    [1850, 1835, 1900, 1903, 1896, 1873, 1898, 1877],
    [1884, 1875, 1964, 1967, 1960, 2025, 1962, 2029],
]
DONORS = [r[6] for r in ROADS]
PAINT = {
    "station": [2004, 1900, 1964, 2000, 1850],
    "source": [*DONORS, 2000, 1900],
    "blank": [],
}
TEMPLATE = sorted(set(sum(ARMS + ROADS, [])))
PAIR_CODES = [(1 << a) + (1 << b) for a, b in PAIRS]


def wiring(turn):
    """Fixed contacts except for the three source hands."""
    aim = {}
    holes = []
    for i, (road, arm) in enumerate(zip(ROADS, ARMS, strict=True)):
        for j in range(1, 12):
            aim[road[j]] = road[j - 1 if j < 6 or j == 6 and not turn else j + 1]
        a, b, c, gate, joint, relay, trap, witness = arm
        aim.update({a: b, b: c, c: gate, gate: joint, joint: relay,
                    relay: ARMS[(i + 1) % 3][4], trap: witness})
        holes.append(witness)
    assert set(aim) == set(TEMPLATE) - set(holes)
    return aim


def embedding(mesh):
    """Match the oriented contact diagram. Reject folds, drains and missing edges."""
    tree = {2000: None, 1833: (2000, None, 0)}
    queue = deque([1833])
    while queue:
        u = queue.popleft()
        parent = tree[u][0]
        doors = whole.chart(u)
        for j, v in enumerate(doors):
            if v in TEMPLATE and v not in tree:
                tree[v] = u, parent, (j - doors.index(parent)) % 3
                queue.append(v)
    assert set(tree) == set(TEMPLATE)
    near = mesh.near.tolist()
    for root in range(2, mesh.sink, 2):
        if not mesh.active[root]:
            continue
        for first in range(3):
            loc = {2000: root}
            for v, item in list(tree.items())[1:]:
                u, parent, shift = item
                k = first if parent is None else near[loc[u]].index(loc[parent]) + shift
                w = near[loc[u]][k % 3]
                if w == mesh.sink or w in loc.values() or w in (0, mesh.bea):
                    break
                loc[v] = w
            else:
                if all(
                    loc[v] in near[loc[u]]
                    and loc[w] in near[loc[u]]
                    and (near[loc[u]].index(loc[v]) - near[loc[u]].index(loc[w])) % 3
                    == (whole.chart(u).index(v) - whole.chart(u).index(w)) % 3
                    for u in TEMPLATE for v in whole.chart(u) if v in loc
                    for w in whole.chart(u) if w in loc
                ):
                    return loc
    return None


def layout(level, shift=0):
    if level == 202:
        mesh = whole.native_map({u + shift for u in TEMPLATE})
        loc = {u: 2 * mesh.names.index((u + shift) // 2) + u % 2 for u in TEMPLATE}
    else:
        mesh = prepare(level, stock=1)
        loc = embedding(mesh)
        if loc is None:
            return None
    assert all(mesh.active[i] for i in loc.values())
    assert all(u % 2 == i % 2 for u, i in loc.items())
    return mesh, loc


def schedules():
    yield "012", [(0, 1, 2)]
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        yield f"{i}{j}/{k}", [(i, j), (k,)]
        yield f"{k}/{i}{j}", [(k,), (i, j)]
    for s in permutations(range(3)):
        yield "/".join(map(str, s)), [(i,) for i in s]


def notebook(b, loc):
    mesh = b.a

    def physical(i):
        return 2 * int(mesh.names[int(i) // 2]) + int(i) % 2

    assert b.settled and not b.stock[mesh.sink]
    used = set(map(int, np.flatnonzero(b.credit + b.debit)))
    assert used.issubset(loc.values())
    out = {}
    for i in sorted(used):
        originals = []
        for code, stamp in zip(PAIR_CODES, b.page[i], strict=True):
            if stamp:
                date, name = divmod(int(stamp), 1 << 32)
                originals.append([code, physical(name - 1), date])
        out[physical(i)] = [b.words(i).tobytes().hex(), originals]
    return out


def run(mesh, loc, paint, turn, relay, reverse, challenge=False, stagger=False):
    """Flip both priority and traversal on the repeat. Names are physical registers."""
    def physical(i):
        return 2 * int(mesh.names[int(i) // 2]) + int(i) % 2

    chart = {u: physical(i) for u, i in loc.items()}
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    mask = np.zeros_like(mesh.mask)
    priority = mesh.priority.copy()
    if reverse:
        for i in loc.values():
            k = int((priority[i] >= 0).sum())
            priority[i, :k] = priority[i, :k][::-1]
    sources = [loc[u] for u in PAINT[paint]]
    for j, s in enumerate(sources):
        mask[s] = 1 << j
    for u, v in wiring(turn).items():
        hand[loc[u]] = mesh.near[loc[u]].tolist().index(loc[v])
    traps = [loc[a[6]] for a in ARMS]
    witnesses = [loc[a[7]] for a in ARMS]
    stock[witnesses] = 0
    if not relay:
        stock[traps] = 0
    opening = replace(mesh, mask=mask, sources=sources, hand=hand, stock=stock,
                      priority=priority)
    cold = Settlement(opening).advance()
    assert cold.settled and not cold.tape.size

    def snapshot(b):
        return notebook(b, loc)

    def purchase(b, price):
        sale = whole.reserve(b, traps * price)
        for j in range(price):
            whole.advance_reserved(sale, traps, reverse=reverse)
            if j < price - 1:
                assert not sale.debit.any() and not sale.credit.any()
        assert int((sale.debit - b.debit).sum()) == int((sale.credit - b.credit).sum()) == 3
        assert np.all(sale.credit[witnesses] == 1) and np.all(sale.debit[traps] == 1)
        return snapshot(sale)

    evidence = {}
    if not relay and not stagger:
        evidence["empty"] = purchase(cold, 2)
    donors = [loc[DONORS[(i - turn) % 3]] for i in range(3)]
    if stagger:
        for starts in product(range(4), repeat=3):
            if min(starts):
                continue
            b = whole.reserve(cold, donors)
            for j in range(max(starts) + 1):
                batch = [d for d, s in zip(donors, starts, strict=True) if s == j]
                whole.advance_reserved(b, batch, limit=2 if j < max(starts) else -1)
            evidence["".join(map(str, starts))] = snapshot(b)
    else:
        evidence.update(regular(cold, donors, reverse, snapshot, purchase, relay))
    if challenge:
        for i in range(3):
            b = whole.reserve(cold, donors)
            whole.advance_reserved(b, [d for d in donors if d != donors[i]],
                                   limit=2, reverse=reverse)
            whole.advance_reserved(b, [donors[i]], reverse=reverse)
            evidence[f"late{i}"] = snapshot(b)
    ports = {physical(i): [[physical(j) if j not in (-1, mesh.sink) else None
                            for j in row[i]] for row in (mesh.near, priority)]
             for i in loc.values()}
    return chart, ports, evidence


def regular(cold, donors, reverse, snapshot, purchase, relay):
    evidence = {}
    for label, groups in schedules():
        b = whole.reserve(cold, donors)
        for group in groups:
            whole.advance_reserved(b, [donors[i] for i in group], reverse=reverse)
        evidence[label] = snapshot(b)
        if not relay:
            evidence[label + "+"] = purchase(b, 1)
    return evidence


def collisions():
    mesh, loc = layout(202)
    cases = {}
    for switch in (0, 1):
        order = mesh.priority.copy()
        if switch:
            row = order[loc[1960]]
            assert row.tolist() == [loc[u] for u in (2025, 1967, 1873)]
            row[1:] = row[1:][::-1]
        experiments = {}
        for turn in (0, 1):
            chart, ports, books = run(replace(mesh, priority=order), loc, "source",
                                      turn, True, False, stagger=True)
            experiments[str(turn)] = books
        cases[str(switch)] = dict(chart=chart, ports=ports, experiments=experiments)
    return cases


def races():
    # Keep one contact chart for all detours and controls. The receiver has
    # an independent empty neighbour for the job both receipts enable.
    prefix = [2014, 2013, 1988, 1827, 1830, 1829, 322, 345]
    suffix = [328, 1841, 1846, 1843, 1852, 1855, 1848, 1837]
    pilots = {17: [332, 335], 19: [350, 347, 330, 335],
              21: [332, 335, 330, 373, 374, 369],
              23: [332, 335, 330, 373, 374, 369, 272, 1801, 1888],
              25: [332, 335, 330, 347, 340, 363, 378, 373, 374, 369]}
    pilots = {k: prefix + middle + suffix for k, middle in pilots.items()}
    # The longest detour reaches 1841 via 1888 instead of 328.
    pilots[23].remove(328)
    paths = {19: [1994, 2037], 21: [1992, 2033, 2038, 2037],
             23: [1994, 2037, 2038, 2035, 2044, 2047]}
    paths = {k: [2014, 2009, 1996, 1999] + middle + [2042] for k, middle in paths.items()}
    support = set(TEMPLATE) | {1838}
    for path in [*pilots.values(), *paths.values()]:
        support.update(path)
    mesh = whole.native_map(support)
    loc = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in support}
    assert all(mesh.active[i] for i in loc.values())
    mask = np.zeros_like(mesh.mask)
    sources = [loc[u] for u in PAINT["source"]]
    mask[sources] = [1, 2, 4, 8, 16]
    donor, stop, finish = (loc[u] for u in (2014, 2002, 1837))
    cases = {}
    for reverse in (0, 1):
        order = mesh.priority.copy()
        assert order[finish].tolist() == [loc[u] for u in (2002, 1848, 1838)]
        if reverse:
            order[finish, :2] = order[finish, 1::-1]
        evidence = {}
        for n, m in product(paths, [0, *pilots]):
            aim = wiring(0)
            path = paths[n]
            aim.update(zip(path, path[1:]))
            if m:
                way = pilots[m]
                assert len(way) == m + 1 and set(way) & set(path) == {2014}
                aim.update(zip(way, way[1:]))
            aim[1837] = 1838
            hand = mesh.hand.copy()
            for u, v in aim.items():
                hand[loc[u]] = mesh.near[loc[u]].tolist().index(loc[v])
            if m:
                assert mesh.near[donor, (int(hand[donor]) + 1) % 3] == loc[2009]
            for control in ("free", "receipt", "clear"):
                stock = mesh.stock.copy()
                stock[[loc[u] for u in (1837, 1877, 2029, 1838)]] = 0
                stock[stop] = int(control == "free")
                opening = replace(mesh, mask=mask, hand=hand, stock=stock,
                                  sources=sources, priority=order)
                cold = Settlement(opening).advance()
                first = [donor] * (2 if m else 1)
                rest = [loc[u] for u in DONORS[1:]]
                extra = [] if control == "free" else [stop]
                b = whole.reserve(cold, first + rest + extra)
                if control == "receipt":
                    whole.advance_reserved(b, first, limit=0)
                    while not b.credit[stop]:
                        assert not b.settled
                        whole.advance_reserved(b, limit=1)
                else:
                    whole.advance_reserved(b, first)
                if extra:
                    assert b.credit[stop] == 1 and not b.debit[stop]
                    whole.advance_reserved(b, extra)
                    assert b.funding_log[stop, 1] == (1,)
                whole.advance_reserved(b, rest)
                evidence[f"{n}/{m}/{control}"] = notebook(b, loc)
        priority = {u: list(whole.priorities(u)) for u in support}
        if reverse:
            priority[1837][:2] = [1848, 2002]
        ports = {u: [whole.chart(u), priority[u]] for u in support}
        cases[str(reverse)] = dict(chart={u: u for u in support}, ports=ports,
                                   experiments=evidence)
    return cases


def acquire():
    cases = {}
    for level, shift in [(202, 0), (202, 8192 * 257), (1, 0), (2, 0), (3, 0), (4, 0)]:
        here = layout(level, shift)
        if here is None:
            print("No embedding", level, flush=True)
            continue
        mesh, loc = here
        name = f"{level}/{shift}"
        print(name, loc[2000], flush=True)
        for reverse in (False, True):
            experiments = {}
            for mode in ("station", "source", "blank"):
                for turn in (0, 1):
                    for relay in (False, True):
                        chart, ports, books = run(mesh, loc, mode, turn, relay, reverse,
                                                  challenge=level == 202 and not shift)
                        experiments[f"{mode}/{turn}/{int(relay)}"] = books
            cases[f"{name}/{int(reverse)}"] = dict(chart=chart, ports=ports,
                                                    experiments=experiments)
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    for name, experiment in [("books", acquire), ("collisions", collisions), ("races", races)]:
        raw = json.dumps(experiment(), sort_keys=True, separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
    print("All books reproduced.")
