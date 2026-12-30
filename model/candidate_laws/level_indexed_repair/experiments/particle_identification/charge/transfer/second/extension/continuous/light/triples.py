"""All common 15-payment preparations on the original 28 occupied catch stations."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
R = run_path(str(LAB / "read.py"))
contacts, working, prices, ball, q, add = (
    R[k] for k in ("contacts", "working", "panel", "ball", "Q", "add")
)
Y, inlet = R["Y"], R["IN"]


def opening():
    book = R["prior"]["book"](LAB / "books.json.gz")
    panel = prices(
        book["cases"]["0/catch/None"]["cold"], book["rosters"][0], Counter(), Counter()
    )
    ready = {u: h for u, (n, h) in panel.items() if n}
    assert len(ready) == 28 and Y not in ready
    return ready


def approaches(active):
    """Boundary of the 28 catch workers on either equally long optical arm."""
    photon = HERE.parents[5] / "photon"
    load = R["prior"]["book"]
    guide = load(photon / "charged_target/guide.json.gz")[:-1] + [
        32676879,
        32676876,
        32676889,
    ]
    arms = ([32676894, 32676893, 32676868], [32676866, 32676871, 32676868])
    stations = set(map(int, load(photon / "field_release/books.json.gz")["rosters"]))
    outside = stations | set(guide) | set(arms[0]) | set(arms[1])
    assert len(outside) == 5186 and not outside.intersection(active | {Y})
    assert {(u, v) for u in active for v in contacts(u) if v in outside} == {
        (32676864, 32676871)
    }
    assert set(contacts(Y)) & outside == {32676868}
    for arm in arms:
        approach = guide[-3:] + arm
        hands = {
            u: contacts(u).index(v)
            for u, v in zip(approach, approach[1:] + [Y], strict=True)
        }
        # Unused branch starts at door zero. Follow an attempted excursion
        # from the only boundary edge into the still-unfired optical guide.
        at = 32676871
        visited = set()
        while at != Y:
            assert at in outside and at not in visited and working(at)
            visited.add(at)
            previous = at
            at = contacts(at)[hands.get(at, 0)]
        assert previous == 32676868
    return outside


def possibilities(active):
    found = {0: [], 1: [], 2: []}

    def visit(path, cold, ready, delta):
        u = path[-1]
        if u == Y:
            if len(path) == 16 and path[-2] == inlet:
                found[q.get(path[0], 0)].append((path, cold))
            return
        if u not in active or len(path) == 16:
            return
        for k in [ready[u]] if u in ready else range(3):
            v = contacts(u)[k]
            if v not in active and v != Y:
                continue
            ledger = delta.copy()
            add(ledger, u, -q.get(v, 0))
            add(ledger, v, q.get(v, 0))
            if ledger.keys() <= ball(v, 4):
                visit(path + [v], {u: k} | cold, ready | {u: (k + 1) % 3}, ledger)

    for u in active:
        visit([u], {}, {}, {u: q[u]} if u in q else {})
    return found


def post(path, ready):
    h = ready.copy()
    for u, v in zip(path, path[1:]):
        assert contacts(u)[h[u]] == v
        h[u] = (h[u] + 1) % 3
    # The other pulse enters Y without first using any of these 28 payers.
    h[Y] = contacts(Y).index(inlet)
    route = [Y]
    while route[-1] in h:
        u = route[-1]
        route.append(contacts(u)[h[u]])
        h[u] = (h[u] + 1) % 3
    assert working(route[-1])
    return tuple(route)


def main():
    base = opening()
    outside = approaches(set(base))
    menu = possibilities(set(base))
    assert [len(menu[s]) for s in (1, 2, 0)] == [10, 3, 62]
    counts = Counter()
    readings = Counter()
    detectors = (32674328, 33360900, 33360898)
    guides = set()
    structure = Counter()
    for trio in product(menu[1], menu[2], menu[0]):
        cold = {}
        if not all(
            cold.setdefault(u, h) == h
            for _, setting in trio
            for u, h in setting.items()
        ):
            continue
        assert [path[0] for path, _ in trio] == list(R["SOURCES"])
        extra = sorted(base.keys() - cold.keys())
        structure[tuple(extra)] += 1
        for turns in product(range(3), repeat=len(extra)):
            hands = cold | dict(zip(extra, turns, strict=True))
            key = tuple(sorted(hands.items()))
            assert key not in guides
            guides.add(key)
            shots = [post(p, hands) for p, _ in trio]
            assert not any(outside.intersection(path) for path in shots)
            first = [
                next((j, u) for j, u in enumerate(route) if u in detectors)
                for route in shots
            ]
            assert tuple(u for j, u in first) == detectors
            for (path, _), route, (j, u) in zip(trio, shots, first, strict=True):
                assert u not in path and set(route).intersection(detectors) == {u}
                if u == 33360900:
                    assert route[j - 1] == {7: 33360903, 11: 33363971}[j]
            readings[tuple(j for j, u in first)] += 1
            assert [a[-1] for a in shots] == [32674328, 33363992, 33360898]
            counts[tuple(len(a) - 1 for a in shots)] += 1
    assert tuple(sorted(base.items())) in guides
    assert readings == {(5, 7, 7): 14, (5, 11, 7): 4}
    print("Contacts from Y to first of three detectors", readings)
    assert structure == {(): 6, (33363981,): 4}
    assert counts == {(5, 19, 7): 16, (5, 21, 7): 2}
    print("Ten compatible path triples on", len(guides), "openings. Y to exits", counts)
    # Retain the minus and zero catches but drop the requirement for a plus catch.
    v = 32674309
    assert base[v] == 1 and R["B"][v][1] == R["B"][v][2]
    assert q.get(v, 0) == q.get(inlet, 0) == 0 and contacts(v)[1] == inlet
    turned = base | {v: 2}
    assert not any(all(turned[i] == j for i, j in c.items()) for _, c in menu[1])
    for s in (2, 0):
        [(p, _)] = [
            (p, c) for p, c in menu[s] if all(base[i] == j for i, j in c.items())
        ]
        assert v not in p
        assert post(p, turned) == (Y, inlet, v, 32674332, v, 33360898)
    print(
        "Two-sign control at unchanged local opening inventory. One common five-payment exit."
    )

    return sorted(guides)


if __name__ == "__main__":
    assert __debug__
    main()
