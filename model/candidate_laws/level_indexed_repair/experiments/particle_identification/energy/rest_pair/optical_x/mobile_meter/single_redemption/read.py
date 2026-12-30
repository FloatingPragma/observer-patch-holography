"""Check the paid clocks and one-time redemption against independent outlet standards."""

from collections import Counter
from functools import reduce
from itertools import accumulate
from math import gcd
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "schedule.py"))
CAL = run_path(str(HERE.parent / "read.py"))
G, CREW, OUT = S["CHART"], S["WORKERS"], S["OUT"]
SITES = {"P": G["P"], "Y": G["Y"], "Z": S["Z"]}
SCORED = S["scored"]()
DONORS = S["schedule"]()


def checked_books(arm, graph, pilots):
    words = {int(k): bytes.fromhex(raw) for k, raw in arm["books"].items()}
    sent, got = Counter(), Counter()
    for u, raw in words.items():
        doors, incoming = graph[str(u)]
        for w in raw:
            mark, op = divmod(w, 8)
            assert op < 6
            if op < 3:
                sent[u, doors[op], mark] += 1
            else:
                got[incoming[op - 3], u, mark] += 1
    assert sent == got
    pilot_sites = set(pilots.values())
    assert all(u in CREW or u in pilot_sites for u, v, mark in sent)
    assert all(mark == 0 for u, v, mark in sent)
    n = 1 + len(DONORS)
    for p in pilot_sites:
        for payee in graph[str(p)][0]:
            assert sent[p, payee, 0] == n
    bins = {}
    for v, pilot in pilots.items():
        incoming = graph[str(v)][1]
        tags = [incoming[op - 3] for op in words[v] if 3 <= op < 6]
        assert len(tags) == len(words[v])
        counts, science = [], 0
        for payer in tags:
            if payer in CREW:
                science += 1
            elif payer == pilot:
                counts.append(science)
                science = 0
            else:
                assert payer in pilot_sites
        assert science == 0 and len(counts) == n and max(counts) <= 1
        bins[v] = counts
    return words, bins


def route_prediction(row, arm, redeemed):
    """Reconstruct each surplus job solely from the resident hands and the named drive."""
    graph = row["graph"]
    pilots = {int(v): u for v, u in row["pilots"].items()}
    assert set(pilots) == set(OUT) and len(set(pilots.values())) == 7
    for v, k in pilots.items():
        assert k in graph[str(v)][1]
        assert set(graph[str(k)][0]).isdisjoint(CREW)
    words, bins = checked_books(arm, graph, pilots)
    hands = {u: row["initial"][str(u)][1] for u in CREW}
    expected = {u: bytearray() for u in CREW}
    for u in CREW:
        assert row["initial"][str(u)][0] == 1 and graph[str(u)][0] == list(G["PEERS"](u))
    for t, donor in enumerate((row["site"] if redeemed else None, *DONORS)):
        u = donor
        while u in hands:
            k = hands[u]
            v = graph[str(u)][0][k]
            expected[u].append(k)
            if v in hands:
                expected[v].append(3 + graph[str(v)][1].index(u))
            hands[u] = (k + 1) % 3
            u = v
        for v in OUT:
            assert bins[v][t] == (v == u)
    assert all(words[u] == expected[u] for u in CREW)
    return {v: list(accumulate(bins[v])) for v in OUT}


def standards():
    data = CAL["load"](HERE.parent / "books.json.gz")
    # Before this assay, four independent named standards established the signed gains.
    old = next(iter(data.values()))
    columns = {}
    for u, books in old["calibration"]["columns"].items():
        paid = CAL["match"](books, old["charts"])
        column = Counter()
        for (payer, payee), n in paid.items():
            if payee in OUT:
                column[payee] += n
        assert column.total() == 822
        columns[int(u)] = column
    anchors = G["CHARGE"]["REF"]
    groups = CAL["GROUPS"]
    a = [[sum(columns[G["MAP"][u]][v] for v in group) for group in groups] for u in anchors]
    gains, det = G["METER"]["BASE"]["solve"](a, [822 * anchors[u] for u in anchors])
    assert det and gains == [3, 3, -3, -4]
    return columns, {v: int(weight) for group, weight in zip(groups, gains, strict=True) for v in group}


def audit(key, row, theory, columns, weights):
    mode, buyer = row["mode"], row["site"]
    width, sense, name = key.split("/")
    assert name == mode and buyer == SITES[mode] and row["warm"] == S["WARM"]
    guide = G["GUIDE"]
    n_site = G["MAP"][G["METER"]["N"]]
    path = [*guide, G["END"]] if mode != "Z" else [*guide[:-1], n_site, SITES["Z"]]
    tickets = row["tickets"]
    assert [t[:2] for t in tickets] == [list(p) for p in zip(path, path[1:])]
    assert tickets[{"P": 7, "Y": 8, "Z": 9}[mode]][1] == buyer
    for u, v, issue, receipt, debit, credit in tickets:
        assert G["PEERS"](u)[issue] == v and 3 <= receipt < 6 and debit > 0 and credit > 0
        if str(v) in row["graph"]:
            assert row["graph"][str(v)][1][receipt - 3] == u
    arms = row["arms"]
    assert set(arms) == {"held", "redeemed", "fresh"}
    assert arms["fresh"] == arms["redeemed"] and arms["held"]["start"] == arms["redeemed"]["start"]
    held = route_prediction(row, arms["held"], False)
    loaded = route_prediction(row, arms["redeemed"], True)
    delta = {v: [x - y for x, y in zip(loaded[v], held[v], strict=True)] for v in OUT}
    assert all(0 <= min(values) <= max(values) <= 1 for values in delta.values())
    assert all(sum(values) == 1 for values in zip(*delta.values(), strict=True))
    def totals(slots):
        return tuple(sum(delta[v][t] for t in slots) for v in OUT)
    def price(counts):
        return sum(weights.get(v, 0) * n for v, n in zip(OUT, counts, strict=True))
    measured = totals(SCORED)
    assert measured == tuple(theory[buyer][v] for v in OUT)
    assert measured == tuple(3 * columns[buyer][v] for v in OUT)
    assert price(measured) == {"P": -2466, "Y": -7398, "Z": 2466}[mode]
    each = [SCORED[i:i + 822] for i in range(0, len(SCORED), 822)]
    blocks = [price(totals(slots)) for slots in each]
    if mode in ("P", "Y"):
        assert len(set(blocks)) == 1
        assert len(SCORED) // reduce(gcd, (*measured, len(SCORED))) == 274
        for slots in each:
            for k in range(3):
                assert tuple(9 * x for x in totals(slots[k::3])) == measured
    else:
        assert blocks == [894, 822, 750]
    print(key, "signed 822-slot blocks", blocks, "full", price(measured), "/ 2466")
    return blocks


def main():
    all_counts, _ = S["certify"]()
    columns, weights = standards()
    with gzip.open(HERE / "receipts.json.gz") as source:
        cases = json.load(source)
    assert set(cases) == {f"{cut}/{mode}" for cut in ("5/1", "6/-1") for mode in SITES}
    results = {key: audit(key, row, all_counts, columns, weights) for key, row in cases.items()}
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "single-redemption-signed-work" and deck["rows"] == ["OW-01", "OW-12"]
    assert [[value["value"] for value in frame["values"]] for frame in deck["frames"]] == [
        ["1", f"{len(DONORS)+1:,}"], ["−1 / −3 / +1", str(DONORS.count(S["Z"]))],
        ["274 readings", " / ".join(str(x) for x in results["5/1/Z"])],
    ]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    return results


if __name__ == "__main__":
    assert __debug__
    main()
