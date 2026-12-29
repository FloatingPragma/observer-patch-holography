"""Read prices, paired jobs and the lowest restored bill on each source setting."""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EARLIER = run_path(str(HERE.parent / "work_balance/read.py"))
MATCH, load = EARLIER["BASE"]["match"], EARLIER["load"]
PATH = (389, 390, 387, 420)
DONORS = {"A": [138], "B": [412], "pair": [138, 412]}


def events(b, row):
    raw = defaultdict(bytearray)
    paid, grants = [], []
    for kind, u, *detail in row["actions"]:
        if kind == "grant":
            assert detail == [b.dates[u]]
            b.fund(u, [u, *detail])
            grants.append(u)
        elif kind == "refused":
            assert detail == [b.dates[u]] and b.stock[u] < 2
        else:
            assert kind == "paid"
            v, d, r = detail
            assert d == b.doors[u] and r == 3 + b.chart[v][1].index(u)
            assert v == b.pay(raw, u)
            paid.append((u, v))
    MATCH(raw, row["books"])
    return paid, grants


def minimum(actions):
    j = 0
    while j < len(actions):
        if actions[j][0] == "refused":
            assert actions[j + 1] == ["grant", *actions[j][1:]]
            assert actions[j + 2][1] == actions[j][1]
            j += 2
        assert actions[j][0] == "paid"
        j += 1


def basket(original, homes, row):
    b = deepcopy(original)
    paid, grants = events(b, row)
    minimum(row["actions"])
    assert Counter(paid) == Counter((u, v) for u in homes for v in b.chart[u][0])
    assert [u for u, v in paid] == [u for u in homes for _ in range(3)]
    return len(grants)


def stocks(b, C, B, probes):
    return tuple(basket(b, [u], probes[str(u)]) for u in (C, B))


def transfer(b, row, route):
    paid, funds = events(b, row)
    minimum(row["actions"])
    pos = 0
    for u, v in zip(route, route[1:]):
        while True:
            p, q = paid[pos]
            pos += 1
            assert p == u
            if q == v:
                break
            assert q not in route
    assert pos == len(paid)
    return paid, funds


def restored_leg(b, route, paid, funds, finish):
    closing, charges = events(b, finish)
    actual = Counter(paid + closing)
    assert actual == Counter((u, v) for u in route[:-1] for v in b.chart[u][0])
    # The receiver may keep its original door throughout. All forwarding
    # homes used a door and must complete at least one turn to restore it.
    low = sum(v not in route for u in route[:-1] for v in b.chart[u][0])
    assert low == len(funds) + len(charges) == len(route)
    return low


def at_cut(b, path, rows):
    reading = {}
    for u in path:
        assay = rows[str(u)]
        price = basket(b, [u], assay)
        first = next(a[2] for a in assay["actions"] if a[0] == "paid")
        reading[u] = price, first
        assert first == b.chart[u][0][b.doors[u]]
    return reading


def restored_trials(b, ref, path, homes, base_price, outward, first, evidence):
    C, B = path[0], path[-1]
    amount = restored_leg(b, path, outward, first, evidence["close"])
    assert b.doors == ref.doors
    assert all(b.stock[u] - ref.stock[u] == int(u == B) - int(u == C) for u in path)
    early = at_cut(b, path, evidence["panel"])
    assert [early[u][0] for u in path] == [2] + [3] * (len(path) - 2) + [2]
    split_credit = base_price - basket(b, homes, evidence["outside"])
    assert split_credit == amount
    support, advance = [], []
    if len(path) > 2:
        support, advance = transfer(b, evidence["support"], path[1:])
    else:
        assert evidence["support"] is None
    back, costs = transfer(b, evidence["back"], path[::-1])
    other = restored_leg(
        b, path[::-1], support + back, advance + costs, evidence["finish"]
    )
    assert b.doors == ref.doors and all(b.stock[u] == ref.stock[u] for u in path)
    end = at_cut(b, path, evidence["final"])
    assert [end[u][0] for u in path] == [1] + [3] * (len(path) - 1)
    final_credit = base_price - basket(b, homes, evidence["final_outside"])
    assert final_credit == amount + other
    return amount, split_credit, other, final_credit, early[C][1]


def check_case(b, path, donors, row):
    C, B = path[0], path[-1]
    homes = sorted({v for u in path for v in b.chart[u][0] if v not in path})
    assert all(not set(b.chart[u][0]).intersection(homes) for u in homes)
    paid, funds = events(b, row["prep"])
    minimum(row["prep"]["actions"])
    assert Counter(paid) == Counter((u, v) for u in donors for v in b.chart[u][0])
    assert [u for u, v in paid if v == C] == donors
    assert Counter(funds) == Counter({u: 3 for u in donors})
    ref = deepcopy(b)
    before = stocks(b, C, B, row["before"])
    assert before == (3 - len(donors), 3)
    base_price = basket(b, homes, row["baseline"])
    outward, first = transfer(b, row["split"], path)
    comparison = None
    if len(donors) == 2:
        comparison = restored_trials(
            deepcopy(b), ref, path, homes, base_price, outward, first, row["restored"]
        )
    else:
        assert row["restored"] is None
    paid, rest = events(b, row["retention"])
    assert not paid and all(u == C for u in rest)
    # The short transfer alone erases the distinction at the source.
    assert b.chart[C][0][b.doors[C]] == 412
    parked = stocks(b, C, B, row["parked"])
    assert parked == (4 - len(donors), 2)
    assert {u: b.stock[u] - ref.stock[u] for u in path} == {
        u: int(u == B) - int(u == C) for u in path
    }
    edge = [(u, v) for u, v in outward if v not in path]
    assert len(edge) == len(first) + len(rest)
    early_credit = base_price - basket(b, homes, row["outside_split"])
    assert early_credit == len(edge)
    inward, returning = transfer(b, row["inward"], path[::-1])
    closed, final = events(b, row["completion"])
    assert all(v in homes for u, v in closed)
    assert [u for u, v in closed] == final
    paid = outward + inward + closed
    assert Counter(paid) == Counter((u, v) for u in path for v in b.chart[u][0])
    assert b.doors == ref.doors
    assert stocks(b, C, B, row["after"]) == before
    assert all(b.stock[u] == ref.stock[u] for u in path)
    changed = {u: n - ref.stock[u] for u, n in b.stock.items() if ref.stock[u] != n}
    assert changed == dict(Counter(v for u, v in paid if v in homes))
    # A restored door used on the path must complete at least one turn.
    # Every external contact made by that turn leaves the corridor. The common
    # endpoint inventory forces the total external funding to cover those exits.
    floor = sum(v in homes for u in path for v in b.chart[u][0])
    cost = len(first) + len(rest) + len(returning) + len(final)
    credit = base_price - basket(b, homes, row["outside"])
    assert cost == floor == credit == len(path) + 2
    return (
        len(first),
        len(rest),
        early_credit,
        len(returning),
        len(final),
        cost,
        credit,
    ), comparison


def audit():
    notes = load(HERE.parents[1] / "books.json.gz")
    chart = {int(u): v for u, v in notes["chart"].items()}
    banks = EARLIER["openings"](chart, notes["sink"])
    archive = load(HERE / "books.json.gz")
    keys = product(banks, range(1, 4), DONORS)
    results = {}
    for k, d, tag in keys:
        row = archive[f"{k}/{d}/{tag}"]
        costs, verified = check_case(
            deepcopy(banks[k]), PATH[: d + 1], DONORS[tag], row
        )
        turned = k == "issue"
        activated = (1 if tag == "pair" else 2) * turned
        assert costs == (
            activated,
            2 * turned - activated,
            2 * turned,
            d,
            3 - 2 * turned,
            d + 3,
            d + 3,
        )
        if tag == "pair":
            assert verified == (
                d + 1,
                d + 1,
                d + 1,
                2 * (d + 1),
                412 if turned else 390,
            )
        results[k, d, tag] = costs, verified
    assert len(archive) == len(results)
    # Compare every displayed numeric value with the independent local bids.
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "source-separation-work" and deck["rows"] == ["OW-16", "OW-31"]
    cells = [[v["value"] for v in f["values"]] for f in deck["frames"]]

    def funds(r):
        return sum(a[0] == "grant" for a in r["actions"])

    def pair_label(values):
        return " / ".join(str(x) for x in values)

    row = archive["issue/3/pair"]
    science = row["restored"]
    assert cells[0] == [
        pair_label(funds(row["before"][str(u)]) for u in (389, 420)),
        pair_label(funds(science["panel"][str(u)]) for u in (389, 420)),
        pair_label(results[k, 3, "pair"][1][-1] for k in ("bypass", "issue")),
    ]
    assert cells[1] == [
        pair_label(results["issue", d, "pair"][1][0] for d in range(1, 4)),
        pair_label(results["issue", d, "pair"][1][1] for d in range(1, 4)),
        pair_label([funds(row["baseline"]), funds(science["outside"])]),
    ]
    pair, single = (results["issue", 3, tag][0] for tag in ("pair", "A"))
    assert cells[2] == [f"{pair[0]} grant", f"{single[0]} grants", f"{pair[2]} grants"]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, prices in audit().items():
        print(key, prices)
