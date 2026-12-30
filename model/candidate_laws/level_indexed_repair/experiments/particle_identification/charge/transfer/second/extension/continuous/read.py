"""Read only bilateral words and task prices. Reconstruct the signed change a second way."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
law = run_path(str(HERE / "bounds.py"))
prior, ball, Q, B = (law[k] for k in ("prior", "ball", "weights", "offsets"))
contacts, working, panel, add = (
    prior[k] for k in ("contacts", "working", "panel", "add")
)
Y, IN, OUT = 32674307, 32674310, 32676868
SOURCES = (32674326, 33358336, 33360900)
P, M = 32674332, 32676864
EXPECTED = (
    {32674323: 2, 32674330: 2, 32674335: 2, P: 1},
    {32670721: 2, M: 2, 33360896: 1},
    {33360903: 2, 33360896: 1},
)


def price_pair(rows):
    # No opening, route, ticket ordinals, other stations or payer labels.
    return tuple(
        next(funds for funds, door, *_ in rows[str(u)] if door == 0) for u in (P, M)
    )


def audit(case, roster, source, mode, opening):
    traffic, credits, debits = Counter(), Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credits)
    assert set(cold) == set(opening)
    vacancy = {"open": None, "catch": Y, "gap": IN}[mode]
    assert all((n - int(u == vacancy), h) == cold[u] for u, (n, h) in opening.items())
    assert price_pair(case["cold"]) == (1, 1)
    stock = Counter({u: n for u, (n, h) in cold.items()})
    assert case["grants"] == ([] if source is None else [source])
    stock.update(case["grants"])
    sign = Q.get(source, 0)
    ledger = {source: sign} if sign else {}
    route = [] if source is None else [source]
    ybook = []

    def observe(rows):
        prices = panel(rows, roster, traffic, credits)
        assert prices.keys() == cold.keys()
        measured = {}
        for u, (held, side) in prices.items():
            n, h = cold[u]
            assert held == stock[u] and side == (h + debits[u]) % 3
            b = B.get(u, (0, 0, 0))
            add(measured, u, Q.get(u, 0) * (held - n) + b[side] - b[h])
        assert measured == ledger and sum(measured.values()) % 3 == sign
        active = {u for u, n in stock.items() if n > 1}
        if active:
            assert active == {route[-1]} and stock[route[-1]] == 2
        if route and len(route) <= 16:
            assert measured.keys() <= ball(route[-1], 4)
        return measured, active

    changes, active = observe(case["admission"])
    assert bool(active) == bool(route)
    arrival = None
    for cut in case["cuts"]:
        assert active
        sent, got = [], []
        for key, raw in cut["entries"].items():
            u = int(key)
            doors, payers = roster[key]
            (word,) = bytes.fromhex(raw)
            assert u in cold and word < 6
            if word < 3:
                assert word == (cold[u][1] + debits[u]) % 3
                sent.append((u, doors[word]))
                debits[u] += 1
            else:
                got.append((payers[word - 3], u))
                credits[u] += 1
            if u == Y:
                ybook.append(word)
        assert sent == got
        ((u, v),) = sent
        assert u == route[-1] and stock[u] == 2
        route.append(v)
        traffic.update(sent)
        stock[u] -= 1
        stock[v] += 1
        add(ledger, u, -Q.get(v, 0))
        add(ledger, v, Q.get(v, 0))
        changes, active = observe(cut["panel"])
        if v == Y:
            assert u == IN and credits[Y] == 1 and len(route) == 16
            assert active == ({Y} if mode == "open" else set())
            assert changes.keys() <= ball(Y, 4) and not changes.keys() <= ball(Y, 3)
            assert (
                sum(n for j, n in changes.items() if j in ball(Y, 3)) % 3
                == (sign + 1) % 3
            )
            arrival = cut["panel"][str(Y)]
    assert not active
    if not route:
        assert not changes and not ybook
        return
    assert len(route) == {"gap": 15, "catch": 16, "open": 17}[mode]
    assert route[14] == IN
    if mode == "gap":
        assert not ybook and arrival is None
    else:
        assert route[15] == Y and arrival
        if mode == "open":
            assert route[16] == OUT and credits[OUT] == 1
    # Y and OUT are neutral, so the complete vector is unchanged from payment 14.
    assert changes == EXPECTED[SOURCES.index(source)]
    pair = price_pair(case["cuts"][-1]["panel"])
    assert pair == ((3, 1), (1, 3), (1, 1))[SOURCES.index(source)]
    assert (pair[0] - pair[1]) // 2 % 3 == sign
    if mode != "gap":
        assert price_pair(case["cuts"][14]["panel"]) == pair
    return route, ybook, arrival, pair


def main():
    archive = prior["book"](HERE / "books.json.gz")
    assert len(archive["rosters"]) == 2 and len(archive["cases"]) == 24
    assert len(ball(Y, 4)) == 31 and set(SOURCES) <= ball(Y, 5) - ball(Y, 4)
    assert tuple(Q.get(u, 0) for u in SOURCES) == (1, 2, 0)
    assert not any(u in Q for u in (IN, Y, OUT))
    assert all(len({row.get(u, 0) for row in EXPECTED}) < 3 for u in ball(Y, 4))
    paths = {}
    opening = None
    for i, roster in enumerate(archive["rosters"]):
        for key, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(key))
            assert payers == sorted(filter(working, doors), reverse=bool(i))
        for mode in ("open", "gap", "catch"):

            def get(s):
                return archive["cases"][f"{i}/{mode}/{s}"]

            if opening is None:
                opening = panel(get(None)["cold"], roster, Counter(), Counter())
                assert all(n in (0, 1) for n, h in opening.values())
            audit(get(None), roster, None, mode, opening)
            results = [audit(get(s), roster, s, mode, opening) for s in SOURCES]
            assert all(row[1:3] == results[0][1:3] for row in results)
            for source, (route, _, _, _) in zip(SOURCES, results):
                assert paths.setdefault(source, route)[: len(route)] == route
    occupied = {u for u, (n, h) in opening.items() if n}
    assert len(occupied) == 29 and occupied == {
        u for route in paths.values() for u in route[:-1]
    }
    assert set(opening) == occupied | ball(Y, 4)
    print(
        "One opening, 29 residents, 46 stations priced. All receipts through Y pass radius four."
    )
    print(
        "Y hears the same payer. Two prices give (3,1), (1,3), (1,1) even with the gap."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
