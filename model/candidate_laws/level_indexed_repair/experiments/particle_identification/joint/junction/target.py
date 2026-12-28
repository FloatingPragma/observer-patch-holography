"""Compare the extra resident at C against a vacant C through the same incidence."""

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
common = runpy.run_path(str(HERE / "check.py"))


@dataclass
class Reading:
    stock: dict
    signed: dict
    ready: dict
    price: dict
    directed_prices: dict


def replay(row, roster, weights, offsets):
    traffic, credits, entries = Counter(), Counter(), Counter()
    events = []

    def observe(raw):
        holding = common["panel"](raw, roster, traffic, credits)
        stock, signed, ready, price, directed_prices = {}, {}, {}, {}, {}
        for u, (n, side) in holding.items():
            stock[u] = n
            signed[u] = (weights.get(u, 0) * n + offsets.get(u, (0, 0, 0))[side]) % 3
            ready[u] = roster[str(u)][0][side]
            first = raw[str(u)][0]
            price[u] = first[0]
            assert first[4] == ready[u] and price[u] == 2 - n
            for cost, _, _, _, payee, _, _ in raw[str(u)]:
                directed_prices.setdefault((u, payee), cost)
            for k, payee in enumerate(roster[str(u)][0]):
                assert directed_prices[u, payee] == 2 - n + (k - side) % 3
        return Reading(stock, signed, ready, price, directed_prices)

    readings = [observe(row["cold"]), observe(row["admission"])]
    for cut in row["cuts"]:
        issues, arrivals = [], []
        for name, raw in cut["entries"].items():
            u = int(name)
            doors, payers = roster[name]
            for word in bytes.fromhex(raw):
                assert 0 <= word < 6
                entries[u] += 1
                if word < 3:
                    v = doors[word]
                    issues.append((u, v, credits[u], entries[u]))
                    traffic[u, v] += 1
                else:
                    v = payers[word - 3]
                    credits[u] += 1
                    arrivals.append((v, u, credits[u], entries[u]))
        (issue,), (arrival,) = issues, arrivals
        assert issue[:2] == arrival[:2]
        events.append((*issue, *arrival[2:]))
        readings.append(observe(cut["panel"]))
    return events, readings


def sparse_difference(left, right, modulus=None):
    assert left.keys() == right.keys()
    delta = {}
    for u in left:
        value = left[u] - right[u]
        if modulus:
            value %= modulus
        if value:
            delta[u] = value
    return delta


def compare(full, vacant, sites, source, q, roster, weights, offsets):
    h, c, a, b, m, n = sites
    assert full["grants"] == vacant["grants"] == [source]
    events, observations = replay(full, roster, weights, offsets)
    quiet_events, references = replay(vacant, roster, weights, offsets)
    route = [source, h, c, h, a, m] if source == a else [source, h, c, h, a, h, b, n]
    assert [e[:2] for e in events] == list(zip(route, route[1:]))
    assert quiet_events == events[:2] and quiet_events[-1][4:] == (1, 1)
    assert max(references[-1].stock.values()) == 1 and max(observations[-1].stock.values()) == 1
    assert observations[0].ready == references[0].ready

    at_c = {c: q}
    split_a = {c: q, a: q, h: -q % 3}
    split_b = {c: q, a: q, b: q, h: q}
    signs = [at_c] * 5 + ([split_a] * 2 if source == a else [split_a] * 2 + [split_b] * 2)
    work = [c] * 4 + route[3:]
    assert len(observations) == len(work) == len(signs)
    for i, (measured, v, predicted) in enumerate(zip(observations, work, signs)):
        # Once vacant C absorbs its receipt, its entire reference is at clearance.
        ref = references[min(i, len(references) - 1)]
        assert sparse_difference(measured.stock, ref.stock) == {v: 1}
        assert sparse_difference(measured.signed, ref.signed, 3) == predicted
        assert (i < 3 or i == len(work) - 1) == (measured.price[v] == 1)
        assert (measured.price[v], ref.price[v]) in ((0, 1), (1, 2))
        # Only this intermediate B-source return finds changed cheapest doors.
        different = source == b and i == 6
        assert (measured.ready[v] != ref.ready[v]) == different
        if different:
            assert (v, measured.ready[v], ref.ready[v]) == (h, b, a)
            assert (measured.directed_prices[h, b], ref.directed_prices[h, b]) == (0, 2)
    return events


def main():
    root = HERE.parents[1]
    data = common["load"](HERE / "books.json.gz")
    weights, offsets = common["calibrate"](common["load"](root / "charge/books.json.gz"))
    previous_meter = common["archived_meter"]()
    pairs = readings = 0
    for sign, h in enumerate(data["hubs"], start=1):
        for role in range(3):
            sites = common["sites_for"](h, role)
            _, c, a, b, m, n = sites
            assert weights[c] == weights[a] == weights[b] == sign
            assert not {h, m, n} & weights.keys()
            for priority, roster in enumerate(data["rosters"]):
                key = f"{h}/{role}/{priority}"
                common["direct_standards"](data, key, roster, c, m, n)
                blank = data["cases"][f"{key}/blank"]
                blank_events, cold = replay(blank, roster, weights, offsets)
                assert not blank["grants"] and not blank_events and cold[0] == cold[1]
                for source, name in ((a, "A"), (b, "B")):
                    full = data["cases"][f"{key}/{name}"]
                    vacant = data["cases"][f"{key}/vacant-{name}"]
                    assert full["cold"] == blank["cold"]
                    events = compare(full, vacant, sites, source, sign, roster, weights, offsets)
                    pairs += 1
                    readings += len(events) + 2
                    if sign == 1 and role == priority == 0:
                        assert previous_meter == (m, a)
                        print(f"{name}  (issuer, receiver, issuer credit/entry, receiver credit/entry)")
                        for u, v, cu, entry_u, cv, entry_v in events:
                            print(f"  {u} -> {v}  {cu}/{entry_u}  {cv}/{entry_v}")
    assert pairs == 24 and readings == 192
    print(f"{pairs} full-minus-vacant comparisons, {readings} paired readings including cold and admission.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
