"""Recover each flight from local notebooks and test localization over ordinary signed units."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EARLIER = run_path(str(HERE.parent / "read.py"))
CONTACTS, WORKING, BALL = (EARLIER[k] for k in ("contacts", "working", "ball"))
WEIGHT = {u: 1 if n == 1 else -1 for u, n in EARLIER["Q"].items() if n}


def recover(source, terminal, trial, roster):
    books = {int(k): bytes.fromhex(w) for k, w in trial["books"].items()}
    used, received = Counter(), Counter()
    route = [source]

    def take(u):
        k = books[u][used[u]]
        used[u] += 1
        return k

    while received[terminal] < trial["stopCredit"]:
        u = route[-1]
        outgoing = take(u)
        assert outgoing in range(3)
        v = roster[str(u)][0][outgoing]
        incoming = take(v)
        assert incoming in range(3, 6) and roster[str(v)][1][incoming - 3] == u
        received[v] += 1
        route.append(v)
    assert all(used[u] == len(w) for u, w in books.items())
    assert trial["nextIssue"] in range(3) and route[-1] == terminal
    return tuple(route)


def outside_equations(route):
    # Each row is the remaining signed amount at one site. Columns are the
    # unknown amounts delivered by a payment to each possible recipient.
    local = defaultdict(Counter)
    local[route[0]][route[0]] = 1
    equations = set()
    for u, v in zip(route, route[1:]):
        local[u][v] -= 1
        local[v][v] += 1
        inside = BALL(v, 4)
        for j, row in local.items():
            if j in inside:
                continue
            coeffs = tuple(sorted((k, n) for k, n in row.items() if n))
            if coeffs:
                equations.add(coeffs)
        # The known modulo-three reading really stays inside on this flight.
        assert all(
            sum(n * WEIGHT.get(k, 0) for k, n in row.items()) % 3 == 0
            for j, row in local.items()
            if j not in inside
        )
    return equations


def rank_mod_five(equations):
    # A nonzero integer minor modulo five is also nonzero over the reals.
    pivots = {}
    for eq in sorted(equations):
        row = {u: n % 5 for u, n in eq if n % 5}
        while row:
            col = min(row)
            a = row[col]
            if col not in pivots:
                inv = pow(a, -1, 5)
                pivots[col] = {u: n * inv % 5 for u, n in row.items()}
                break
            for u, n in pivots[col].items():
                new = (row.get(u, 0) - a * n) % 5
                if new:
                    row[u] = new
                else:
                    row.pop(u, None)
    return len(pivots)


def outside_integer(route, amount):
    source = route[0]
    local = Counter({source: WEIGHT.get(source, 0)})
    for u, v in zip(route, route[1:]):
        current = amount(u, v)
        local[u] -= current
        local[v] += current
        assert sum(local.values()) == WEIGHT.get(source, 0)
        yield v, {j: n for j, n in local.items() if n and j not in BALL(v, 4)}


def check_resolution(routes):
    # For each source and receipt, these are the signed exterior balances
    # in the eleven-term contrast. Every named stop is a first receipt.
    bills = {
        32676866: {33358343: ((32674310, -1),)},
        33360896: {
            32674323: ((33360896, 1),),
            32674332: ((33363971, 1), (33363969, 1)),
            32674309: ((33363974, 1),),
        },
        33360898: {
            32674321: ((32674310, 1), (33360898, -1)),
            33360908: ((32674307, 1),),
            32674307: ((33360900, 1), (33360926, 1)),
            32674310: ((33360925, 1),),
        },
    }
    contrast = Counter()
    used = 0
    for route in routes:
        source = route[0]
        if source not in bills:
            continue
        local = defaultdict(Counter)
        local[source][source] = 1
        credits = Counter()
        for u, v in zip(route, route[1:]):
            credits[v] += 1
            local[u][v] -= 1
            local[v][v] += 1
            if credits[v] == 1:
                for site, multiplier in bills[source].get(v, ()):
                    assert site not in BALL(v, 4)
                    for k, coefficient in local[site].items():
                        contrast[k] += multiplier * coefficient
                    used += 1
    assert used == 11
    assert {k: n for k, n in contrast.items() if n} == {33360896: 3, 33360898: -3}


def common_intake(corrections):
    archive = EARLIER["prior"]["book"](HERE.parent / "books.json.gz")
    panel = archive["rosters"][0]
    for source, sign in zip(EARLIER["SOURCES"], (1, -1, 0), strict=True):
        cuts = archive["cases"][f"0/open/{source}"]["cuts"][:15]
        route = [source]
        for cut in cuts:
            u = route[-1]
            byte = bytes.fromhex(cut["entries"][str(u)])
            assert len(byte) == 1 and byte[0] < 3
            v = panel[str(u)][0][byte[0]]
            assert bytes.fromhex(cut["entries"][str(v)]) == bytes(
                [3 + panel[str(v)][1].index(u)]
            )
            route.append(v)
        fitted = [
            (i, rest)
            for i, (_, rest) in enumerate(
                outside_integer(
                    route,
                    lambda u, v: WEIGHT.get(v, 0) + 3 * corrections.get((u, v), 0),
                ),
                1,
            )
            if rest
        ]
        assert fitted == ([(14, {32674325: 3})] if sign == 1 else [])
        stages = list(outside_integer(route, lambda u, v: WEIGHT.get(v, 0)))
        assert all(not remainder for _, remainder in stages[:-1])
        y, remainder = stages[-1]
        assert y == EARLIER["Y"] and remainder == ({source: 3 * sign} if sign else {})
        assert sign - sum(remainder.values()) == -2 * sign


def main():
    openings = json.loads((HERE / "routes.json").read_text())
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [a["reverse"] for a in archive] == [False, True]
    corrections = {
        (u, v): change for u, v, change in json.loads((HERE / "edges.json").read_text())
    }
    assert len(corrections) == 30

    def edge_amount(u, v):
        a = WEIGHT.get(v, 0) + 3 * corrections.get((u, v), 0)
        assert abs(a) <= 2
        return a

    for panel in archive:
        roster = panel["roster"]
        for k, (doors, peers) in roster.items():
            assert tuple(doors) == CONTACTS(int(k))
            assert peers == sorted(filter(WORKING, doors), reverse=panel["reverse"])
        equations = set()
        recovered = []
        links = set()
        for p, trial in zip(openings, panel["cases"], strict=True):
            route = recover(p[0], p[-1], trial, roster)
            assert list(route) == p
            recovered.append(route)
            equations |= outside_equations(route)
            links.update(zip(route, route[1:]))
            assert all(not rem for _, rem in outside_integer(route, edge_amount))
        assert len(openings) == 24 and sum(len(p) - 1 for p in openings) == 438
        assert len(links) == 330 and corrections.keys() <= links
        columns = {u for row in equations for u, n in row}
        assert len(equations) == 169 and len(columns) == 141
        assert {WEIGHT.get(u, 0) for u in columns} == {-1, 0, 1}
        assert all(sum(n for _, n in row) == 0 for row in equations)
        assert rank_mod_five(equations) == 140
        check_resolution(recovered)
    common_intake(corrections)
    print(
        "438 transfers: exact real rank 140 on 141 sites; only a common receipt weight survives."
    )
    print(
        "Centred integer readings at Y are -2,+2,0. A directed integer table passes all 24 flights."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
