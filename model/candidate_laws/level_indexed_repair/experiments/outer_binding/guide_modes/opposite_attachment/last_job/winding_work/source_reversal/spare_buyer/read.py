"""Check the new setup, replay each signed flight and read the conditional sales at 559."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
JOB = OLD["JOB"]
BUYER, OLD_SPARE, NEW_SPARE = 195, 203, 3035


def read_probe(raw, chart, stock, hands, sink):
    assert stock[421] == 1
    stock[421] += 1
    route = OLD["track"](raw["free"], 421, chart, stock.copy(), hands.copy(), sink)
    held = OLD["track"](raw["gated"], 421, chart, stock, hands, sink, stop=559)
    assert held == (route[: route.index(559) + 1] if 559 in route else route)
    notice = defaultdict(bytearray)
    stock[636] += 3
    for _ in range(3):
        OLD["issue"](636, chart, stock, hands, sink, notice)
    assert JOB["decode"](raw["notice"]) == notice
    JOB["sale"](raw["basket"], 559, chart, stock.copy(), hands.copy(), 3)
    sale = defaultdict(bytearray)
    admitted = 0
    while stock[559] >= 2:
        OLD["issue"](559, chart, stock, hands, sink, sale)
        admitted += 1
    assert JOB["decode"](raw["sale"]) == sale
    assert admitted == raw["accepted"] == 1 + (559 in route)
    return route


def verify():
    old = OLD["load"](HERE.parent / "books.json.gz")
    new = OLD["load"](HERE / "books.json.gz")
    base = OLD["load"](HERE.parents[2] / "level202.json.gz")
    guide = OLD["load"](HERE.parents[4] / "level202.json.gz")
    late = OLD["load"](HERE.parents[3] / "late.json")["202"]
    initial = dict(zip(guide["sites"], late["hands"][:-1], strict=True))
    chart = {int(u): pair for u, pair in new["chart"].items()}
    for roster in (old["chart"], base["chart"]):
        for u, pair in roster.items():
            assert chart.setdefault(int(u), pair[:2]) == pair[:2]
    assert chart[NEW_SPARE][0] == [3212, 2862, 3208]
    distant = {NEW_SPARE, *chart[NEW_SPARE][0]}
    assert new["source"] == old["source"] == base["source"]
    assert new["sink"] == old["sink"] == base["sink"]
    assert new["preparations"] == old["preparations"]
    assert set(new["cases"]) == set(old["cases"]) and len(new["cases"]) == 16
    sink = new["sink"]
    measured = {}
    for dose, ends in OLD["ENDS"].items():
        stock0 = Counter(base["residents"])
        stock0[new["source"]] += dose
        hands0 = {u: initial.get(u, 0) for u in chart}
        JOB["balances"](
            JOB["decode"](new["preparations"][str(dose)]), chart, stock0, hands0, sink
        )
        assert stock0[NEW_SPARE] == stock0[OLD_SPARE] == 1 and stock0[BUYER] == 2
        for advanced, forward, release in product((0, 1), repeat=3):
            k = f"{dose}/{advanced}/{forward}/{release}"
            row, prior = new["cases"][k], old["cases"][k]
            for case in (row, prior):
                assert distant.isdisjoint(map(int, case["flight"]))
                assert distant.isdisjoint(map(int, case["probe"]["free"]))
            stock, hands = stock0.copy(), hands0.copy()
            setup = defaultdict(bytearray)
            for u in (BUYER, BUYER, BUYER, BUYER if advanced else NEW_SPARE):
                stock[u] += 1
                v = OLD["issue"](u, chart, stock, hands, sink, setup)
                stock[v] -= 1
                stock[sink] += 1
            assert JOB["decode"](row["alignment"]) == setup
            fill = ends[0] if forward else OLD["DUMMY"]
            assert stock[fill] == 0
            stock[fill] += 1
            assert OLD["quote"](row["opening"], ends, chart, stock, hands) == -3
            if release:
                flight = OLD["track"](row["flight"], BUYER, chart, stock, hands, sink)
                assert flight[-1] == ends[forward] and NEW_SPARE not in flight
            else:
                assert not row["flight"] and stock[BUYER] == 2
                stock[BUYER] -= 1
                stock[sink] += 1
            closed = OLD["quote"](row["closed"], ends, chart, stock, hands)
            assert closed == (-3 if not release else 3 if advanced else -9)
            assert all(row[j] == prior[j] for j in ("opening", "flight", "closed"))
            raw = row["probe"]
            route = read_probe(raw, chart, stock, hands, sink)
            if advanced:
                assert row == prior
            if dose == 874 or not release:
                assert row["probe"] == prior["probe"]
            if release:
                assert (
                    route.count(559) == 1 - advanced and raw["accepted"] == 2 - advanced
                )
                assert all(
                    raw[j] == prior["probe"][j]
                    for j in ("gated", "notice", "basket", "accepted", "sale")
                )
                if dose == 878 and not advanced:
                    _, _, previous = OLD["trial"](
                        prior,
                        dose,
                        advanced,
                        forward,
                        release,
                        stock0,
                        hands0,
                        chart,
                        sink,
                    )
                    visit = route.index(OLD_SPARE)
                    assert visit == previous.index(OLD_SPARE) == 30
                    assert route[: visit + 1] == previous[: visit + 1]
                    assert previous[visit + 1] == 162
                    assert route[visit : visit + 2] == [203, 160]
            measured[dose, advanced, forward, release] = route
        for advanced in (0, 1):
            assert measured[dose, advanced, 0, 1] == measured[dose, advanced, 1, 1]
            route = measured[dose, advanced, 0, 1]
            print(
                f"{dose}, {'advanced' if advanced else 'original'}: probe {len(route) - 1} payments to {route[-1]}, {route.count(559)} receipts at 559."
            )
    # Acquired beyond the registered outgoing payment: compare the complete
    # remaining paths after the local detour has rejoined at 421.
    for n, length, end in ((874, 28, sink), (878, 38, 575)):
        first, second = (measured[n, a, 0, 1] for a in (0, 1))
        assert first[:5] == [421, 486, 559, 486, 421]
        assert second[:3] == [421, 486, 421]
        assert first[4:] == second[2:]
        assert len(first[4:]) - 1 == length and first[-1] == second[-1] == end
    return measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
