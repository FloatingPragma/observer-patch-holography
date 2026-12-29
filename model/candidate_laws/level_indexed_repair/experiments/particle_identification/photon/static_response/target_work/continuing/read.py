"""Read one continuous set of bilateral books and predict purchasing power at each hold."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "read.py"))


def audit():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    sites, roster = d["sites"], d["roster"]
    assert len(sites) == len(set(sites)) == len(d["initial"]) == 14
    assert len(d["stages"]) == 9 and len(d["reports"]) == 10
    stock, hands = (
        Counter({u: 1 for u in sites}),
        dict(zip(sites, d["initial"], strict=True)),
    )
    traffic, clocks = Counter(), Counter()

    def accept(tkt, holdings, doors, paid, credits):
        u, k, ordinal, sender_clock, v, slot, receiver_clock = tkt
        assert holdings[u] >= 2 and doors[u] == k
        assert roster[str(u)][0][k] == v and roster[str(v)][1][slot - 3] == u
        assert 0 <= k < 3 and 3 <= slot < 6
        paid[u, v] += 1
        assert paid[u, v] == ordinal and credits[u] == sender_clock
        credits[v] += 1
        assert credits[v] == receiver_clock
        holdings[u] -= 1
        holdings[v] += 1
        doors[u] = (doors[u] + 1) % 3

    def read_price(u, events, funds, doors, paid, credits):
        for tkt in events[:-1]:
            assert tkt[0] == u
            accept(tkt, funds, doors, paid, credits)
        assert funds[u] == 1 and events[-1] == 8
        return len(events) - 1

    def panel(raw):
        assert set(raw) == {str(u) for u in sites}
        return [
            read_price(
                u,
                raw[str(u)],
                stock.copy(),
                hands.copy(),
                traffic.copy(),
                clocks.copy(),
            )
            for u in sites
        ]

    def read_flight(funds, doors, paid, credits, source, active, flight):
        funds[sites[source]] += 1
        for tkt in flight:
            assert [u for u in active if funds[u] > 1] == [tkt[0]]
            accept(tkt, funds, doors, paid, credits)
        assert all(funds[u] == 1 for u in active)

    probe_books = json.loads(gzip.decompress((HERE / "probes.json.gz").read_bytes()))
    assert len(probe_books) == 19

    def read_probes(k, active):
        row = probe_books[k]
        blank = read_price(
            sites[0],
            row["dark"],
            stock.copy(),
            hands.copy(),
            traffic.copy(),
            clocks.copy(),
        )
        costs = {}
        expected = {s for t in "12345" for s in (t, "3" + t, t + "3")}
        assert set(row["trials"]) == expected
        for key, (flights, test) in row["trials"].items():
            funds, doors, paid, credits = (
                stock.copy(),
                hands.copy(),
                traffic.copy(),
                clocks.copy(),
            )
            for char, flight in zip(key, flights, strict=True):
                read_flight(funds, doors, paid, credits, int(char), active, flight)
            costs[key] = read_price(sites[0], test, funds, doors, paid, credits) - blank
        for t in "12345":
            assert costs[t + "3"] == costs["3" + t]
        return costs

    probe_costs = []
    panels = [panel(d["reports"][0])]
    inputs, outputs = [], []
    trials = 0
    for i, stage in enumerate(d["stages"]):
        if i < 6:
            assert stage["held"] == []
            counts = [2, 3, 3, 3, 3, 3]
            if i:
                counts[i] += 3
                counts[(i - 1) % 6] -= 1
                counts[(i + 1) % 6] -= 1
            assert stage["sources"] == [
                j for j, n in enumerate(counts) for _ in range(n)
            ]
        else:
            held, src, n = [([0], 3, 18), ([0, 1], 4, 55), ([0, 1, 5], 3, 7)][i - 6]
            assert stage["held"] == held and stage["sources"] == [src] * n
        active = [sites[j] for j in range(7) if j not in stage["held"]]
        before, opening = traffic.copy(), hands.copy()
        for s, shot in zip(stage["sources"], stage["shots"], strict=True):
            if i == 6:
                probe_costs.append(read_probes(len(probe_costs), active))
                assert probe_books[len(probe_costs) - 1]["trials"]["3"][0] == [shot]
            read_flight(stock, hands, traffic, clocks, s, active, shot)
            trials += 1
        if i == 6:
            probe_costs.append(read_probes(18, active))
        assert hands == opening
        after = panel(d["reports"][i + 1])
        assert sum(after) == trials
        if i < 6:
            inputs.append(list(map(F, counts)))
            rates = []
            for u in sites[:6]:
                tally = {traffic[u, v] - before[u, v] for v in roster[str(u)][0]}
                (value,) = tally
                rates.append(F(value))
            outputs.append(rates)
            if i == 5:
                g = [
                    PARENT["solve"](inputs, [row[t] for row in outputs])
                    for t in range(6)
                ]
                h = [[v / row[t] for v in row] for t, row in enumerate(g)]
        else:
            t = stage["held"]
            joint = PARENT["solve"](
                [[h[a][b] for b in t] for a in t], [h[a][src] for a in t]
            )
            forecast = [n * prob for prob in joint]
            observed = [after[j] - panels[-1][j] for j in t]
            assert forecast == observed
            print("Held ring slots", t, "predicted and paid job increases", observed)
        panels.append(after)
    assert panels[-1][:6] == [10, 4, 0, 0, 0, 1]
    assert sum(panels[6]) == 107 and trials == 187
    assert g[3][3] == F(23, 51) and g[0][3] == F(1, 17)
    assert [list(row) for row in g] == PARENT["STATIC"]["read_archive"](
        "books.json.gz"
    )[1]["one"]
    print(
        "107 calibration admissions, 80 held admissions, 140 independently priced reporter cuts."
    )
    print(
        "Last stage: slot 0 can still afford",
        panels[-1][0],
        "jobs; its newly captured increment is zero.",
    )
    for t in "12345":
        assert probe_costs[0][t] == probe_costs[-1][t]
        mixed = [r["3" + t] - r["3"] - r[t] for r in probe_costs[:-1]]
        assert mixed == [
            b[t] - a[t] for a, b in zip(probe_costs[:-1], probe_costs[1:], strict=True)
        ]
        assert sum(mixed) == 0 and min(mixed) == -1 and max(mixed) == 1
        assert all(-1 <= sum(mixed[a:b]) <= 1 for a in range(19) for b in range(a, 19))
        if t == "4":
            assert [mixed.count(v) for v in (-1, 0, 1)] == [2, 14, 2]
        print(
            "Probe at",
            sites[int(t)],
            "negative, zero and positive mixed work:",
            [mixed.count(j) for j in (-1, 0, 1)],
        )
    return g, panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
