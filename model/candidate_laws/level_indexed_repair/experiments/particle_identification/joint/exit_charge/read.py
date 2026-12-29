"""Read bilateral tickets and independent work panels; infer the signed ring meter."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[1] / "charge"
PRICES = runpy.run_path(str(CHARGE / "transfer/check.py"))["panel"]
RING_READER = runpy.run_path(str(CHARGE / "buried_target/read.py"))
TASKS = ((1, 1, 1), (1, 1, -1), (1, 1, 1), (-1, -1, -1), (-1, -1, 1), (-1, -1, -1))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def terminal_savings(cold, panel, rim):
    """Read the first cumulative price paying each physical door on each cut."""
    def first_costs(rows, u):
        return {r[1]: r[0] for r in rows[str(u)][:3]}

    savings = []
    for u in rim:
        before, after = first_costs(cold, u), first_costs(panel, u)
        savings.append(tuple(before[k] - after[k] for k in range(3)))
    return savings


def differential(savings):
    return F(sum(sign * saving for signs, row in zip(TASKS, savings)
                 for sign, saving in zip(signs, row)), 3)


def paid_boundary(settings, key, sites, roster):
    rim = sites[6:]
    assert len({v for u in rim for v in roster[str(u)][0]}) == 18
    prices = [[] for u in rim]
    for side in range(3):
        row = settings[f"{key}/{side}"]
        for j, (u, attempts) in enumerate(zip(rim, row["work"], strict=True)):
            assert len(attempts) in (2, 3)
            assert all(a == {"status": 8, "books": {}} for a in attempts[:-1])
            v = roster[str(u)][0][side]
            slot = roster[str(v)][1].index(u) + 3
            assert attempts[-1] == {"status": 0, "books": {str(u): f"{side:02x}", str(v): f"{slot:02x}"}}
            prices[j].append(len(attempts) - 1)
    return prices


def exit_calibration(books, weights, sites):
    index = {u: i for i, u in enumerate(sites)}
    assert books["ring"] + books["rim"] == sites
    doors, slots = zip(*[tuple([index.get(v) for v in row] for row in books["charts"][str(u)])
                         for u in sites])
    openings = RING_READER["OPENINGS"]
    selected = [RING_READER["rooted"](h, doors, -1) for h in openings]
    assert sum(selected) == 320
    response = []
    for i in range(6):
        paths = [RING_READER["decode"](row, -1, i, h, doors, slots)
                 for row, h, keep in zip(books["cases"][f"-1/{i}"], openings, selected) if keep]
        exits = Counter(p[-1] - 6 for p in paths)
        paid = Counter(edge for path in paths for edge in zip(path, path[1:]))
        assert all(len({paid[u, v] for v in doors[u]}) == 1 for u in range(6))
        response.append(sum(F(n, 320) * weights[j] for j, n in exits.items()))
    assert all(3 * q == response[(i-1) % 6] + response[(i+1) % 6] + weights[i]
               for i, q in enumerate(response))
    return response


def track(row, roster, sites, weights):
    ring, rim = sites[:6], sites[6:]
    q = dict(zip(sites, weights))
    offsets = {}
    for u in ring:
        values = [F(0)]
        for v in roster[str(u)][0]:
            values.append(values[-1] + q[u] - q[v])
        assert values[-1] == 0
        offsets[u] = values[:3]
    offsets.update({u: [F(0)] * 3 for u in rim})
    traffic, credits, outgoing = Counter(), Counter(), Counter()
    cold = PRICES(row["cold"], roster, traffic, credits)
    stock = Counter({u: int(u in ring) for u in sites})
    assert cold.keys() == stock.keys() and all(cold[u][0] == stock[u] for u in sites)
    stock.update(row["grants"])
    ledger = Counter()
    for u in row["grants"]:
        ledger[u] += q[u]
    source_reading = sum(ledger.values())
    words = {u: "" for u in sites}

    def observe(panel):
        measured = PRICES(panel, roster, traffic, credits)
        observed = {}
        for u, (s, h) in measured.items():
            n0, h0 = cold[u]
            assert (s, h) == (stock[u], (h0 + outgoing[u]) % 3)
            observed[u] = (s - n0) * q[u] + offsets[u][h] - offsets[u][h0]
            assert observed[u] == ledger[u]
        assert sum(observed.values()) == source_reading
        sign = {u: v for u, v in observed.items() if v}
        excess = {u: n - cold[u][0] for u, n in stock.items() if n != cold[u][0]}
        return sign, excess

    observations = [observe(row["admission"])]
    for cut in row["cuts"]:
        issued, received = Counter(), Counter()
        for name, raw in cut["entries"].items():
            u = int(name)
            words[u] += raw
            for byte in bytes.fromhex(raw):
                assert byte < 6
                if byte < 3:
                    assert u in ring and stock[u] >= 2
                    issued[u, roster[name][0][byte]] += 1
                    outgoing[u] += 1
                else:
                    received[roster[name][1][byte - 3], u] += 1
                    credits[u] += 1
        assert issued and issued == received
        for (u, v), n in issued.items():
            stock[u] -= n
            stock[v] += n
            ledger[u] -= n * q[v]
            ledger[v] += n * q[v]
        traffic.update(issued)
        observations.append(observe(cut["panel"]))
    return observations, words


def main():
    data = load(HERE / "books.json.gz")
    prior = load(CHARGE / "buried_target/books.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites, cases = ring + rim, data["cases"]
    tasks = load(HERE / "tasks.json.gz")
    price = {key: paid_boundary(tasks, key, sites, data["roster"]) for key in cases}
    assert price["out/blank"] == [[2, 2, 2]] * 6
    weights = []
    for j, u in enumerate(rim):
        row = cases[f"out/{j + 6}"]
        assert row["grants"] == [u] and not row["cuts"]
        savings = terminal_savings(row["cold"], row["admission"], rim)
        assert savings == [((1, 1, 1) if k == j else (0, 0, 0)) for k in range(6)]
        direct = [[2 - cost for cost in costs] for costs in price[f"out/{j+6}"]]
        assert [tuple(r) for r in direct] == savings
        weights.append(differential(direct))
    assert weights == [1, F(1, 3), 1, -1, -F(1, 3), -1]
    interior = exit_calibration(prior, weights, sites)
    assert interior == [F(1, 3)] * 3 + [-F(1, 3)] * 3
    equal_weight = (1, 1, 0, -1, -1, 0)
    simple = exit_calibration(prior, equal_weight, sites)
    assert simple == [F(1, 2), F(1, 2), 0, -F(1, 2), -F(1, 2), 0]
    for key, row in cases.items():
        setting, label = key.split("/")
        snapshots, words = track(row, data["roster"], sites, interior + weights)
        totals = terminal_savings(row["cold"], row["cuts"][-1]["panel"] if row["cuts"] else row["admission"], rim)
        for side in range(3):
            assert tasks[f"{key}/{side}"]["science"] == [words[u] for u in sites]
        dark = price[setting + "/blank"]
        assert dark == [[2, 2, 2]] * 6
        assert totals == [tuple(x-y for x, y in zip(b, a)) for b, a in zip(dark, price[key])]
        final_work = F(sum(map(sum, totals)), 3)
        assert final_work == len(row["grants"])
        if label == "blank":
            assert not row["grants"] and snapshots == [({}, {})]
        elif setting in ("forward", "reverse"):
            start = int(label)
            stride = 1 if setting == "forward" else -1
            path = [ring[(start + stride * i) % 6] for i in range(4)]
            assert row["grants"] == [path[0]]
            s = interior[start]
            for cut, location in zip(snapshots[:3], path):
                assert cut == ({location: s}, {location: 1})
            u, v = path[2:]
            assert snapshots[3] == ({u: 2 * s, v: -s}, {v: 1})
            opening = tuple(data["roster"][str(u)][0].index(ring[(i+stride) % 6])
                            for i, u in enumerate(ring))
            idx = RING_READER["OPENINGS"].index(opening)
            selected = RING_READER["rooted"](opening, [
                [sites.index(v) for v in data["roster"][str(u)][0]] for u in ring], -1)
            assert selected == (setting == "reverse")
            assert [words[u] for u in sites] == prior["cases"][f"-1/{start}"][idx]
            if setting == "forward":
                other, _ = track(row, data["roster"], sites, [*simple, *equal_weight])
                for cut, location in zip(other[:2], path):
                    assert cut == ({location: simple[start]}, {location: 1})
                assert other[2] == ({path[1]: simple[start]}, {path[2]: 1})
        elif label == "0+3":
            assert row["grants"] == [ring[0], ring[3]]
            assert differential(totals) == 0 and final_work == 2
        elif label in ("0", "3"):
            assert final_work == 1 and differential(totals) == (1 if label == "0" else -1)
    print("320 independently selected openings per source give ring weights", list(map(str, interior)))
    print("Four one-grant flights carry the entire signed difference for two successive handoffs.")
    print("Both forward flights use an opening excluded from the 320-setting calibration.")
    print("The next handoff leaves twice the initial sign behind and sends the opposite sign onward.")
    print("The outward opposite pair delivers two deposits with zero differential reading.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
