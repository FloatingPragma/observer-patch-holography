"""Independently compare local task prices, signed inventories and paired tickets."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import calibrate  # noqa: E402

FIXTURES = [(1, 32676866, 32670725, 32670726), (-1, 32674318, 32674313, 32676880)]


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def sparse(values):
    return {u: value % 3 for u, value in values.items() if value % 3}


def panel(rows, roster, traffic, credits):
    # Payees are held on two disposable copies, one per payer lane.
    readings = {}
    for lane in (0, 1):
        clocks = credits.copy()
        for u in sorted(int(key) for key in rows if int(key) % 2 == lane):
            costs = {}
            turns = Counter()
            first = None
            for j, (funds, k, ordinal, cu, v, slot, cv) in enumerate(rows[str(u)]):
                assert roster[str(u)][0][k] == v and roster[str(v)][1][slot - 3] == u
                assert 0 <= k < 3 and 3 <= slot < 6 and v % 2 != lane
                if first is None:
                    first = k
                assert k == (first + j) % 3 and cu == credits[u]
                assert ordinal == traffic[u, v] + turns[v] + 1
                clocks[v] += 1
                assert cv == clocks[v]
                if funds:
                    value = funds - 3 * turns[v]
                    assert costs.setdefault(k, value) == value
                turns[v] += 1
            assert len(costs) == 3
            holding = 2 - min(costs.values())
            assert all(
                value == 2 + (k - first) % 3 - holding for k, value in costs.items()
            )
            readings[u] = (holding, first)
    return readings


def audit(row, roster, q, offsets, source, relay, target):
    traffic, credits = Counter(), Counter()
    cold = panel(row["cold"], roster, traffic, credits)
    stock = Counter({source: 1, relay: 1})
    assert {u: n for u, (n, h) in cold.items()} == {source: 1, relay: 1, target: 0}
    stock.update(row["grants"])
    signed = Counter({u: q.get(u, 0) * n for u, n in Counter(row["grants"]).items()})
    words = defaultdict(list)
    relay_dates = []

    def observe(rows):
        measured = panel(rows, roster, traffic, credits)
        assert set(measured) == {source, relay, target}
        local = {}
        for u, (holding, side) in measured.items():
            previous, original = cold[u]
            assert holding == stock[u]
            assert side == (original + sum(w < 3 for w in words[u])) % 3
            local[u] = (
                q.get(u, 0) * (holding - previous)
                + offsets[u][side]
                - offsets[u][original]
            )
        # The signed ledger covers every register touched by any scientific
        # grant or payment, including ones outside the three panel stations.
        assert sparse(local) == sparse(signed)
        free = {u: n - 1 for u, n in stock.items() if n > 1}
        return sparse(local), free

    snapshots = [observe(row["admission"])]
    second = None
    for cut in row["cuts"]:
        issued, received = Counter(), Counter()
        got_second = False
        for name, raw in cut["entries"].items():
            u = int(name)
            doors, payers = roster[name]
            for w in bytes.fromhex(raw):
                assert w < 6
                words[u].append(w)
                if w < 3:
                    v = doors[w]
                    issued[u, v] += 1
                    if (u, v) == (relay, target):
                        relay_dates.append((credits[u], len(words[u])))
                else:
                    v = payers[w - 3]
                    received[v, u] += 1
                    credits[u] += 1
                    if u == target and credits[u] == 2:
                        got_second = True
        assert issued and issued == received
        for (u, v), n in issued.items():
            stock[u] -= n
            stock[v] += n
            signed[u] -= n * q.get(v, 0)
            signed[v] += n * q.get(v, 0)
        assert min(stock.values()) >= 0
        traffic.update(issued)
        reading = observe(cut["panel"])
        snapshots.append(reading)
        if got_second:
            assert second is None
            second = reading
    assert not snapshots[-1][1]
    return snapshots, second, traffic, words[target], relay_dates


def main():
    q, offsets = calibrate(book(HERE.parent / "books.json.gz"))
    data = book(HERE / "books.json.gz")
    for sign, s, u, t in FIXTURES:
        symbol = "+" if sign == 1 else "-"
        assert (q[s], q.get(u, 0), q[t]) == (sign % 3, 0, -sign % 3)
        for p, roster in enumerate(data["rosters"]):

            def read(name, grants):
                row = data["cases"][f"{symbol}/{p}/{name}"]
                assert row["grants"] == grants
                return audit(row, roster, q, offsets, s, u, t)

            blank = read("blank", [])
            source = read("source", [s])
            pump = read("pump", [u] * 4)
            full = read("combined", [s] + [u] * 4)
            turned = read("turned", [s] + [u] * 4)
            assert [
                trial[2].total() for trial in (blank, source, pump, full, turned)
            ] == [0, 1, 6, 9, 7]
            for trial in (full, turned):
                assert trial[0][0] == ({s: sign % 3}, {s: 1, u: 4})
                assert all(set(charges) <= {s, u, t} for charges, _ in trial[0])
            assert full[1] == ({t: sign % 3}, {t: 1})
            assert full[0][-1] == ({t: sign % 3}, {})
            assert (full[2][u, s], full[2][s, u], full[2][u, t]) == (2, 1, 2)
            assert full[3] == turned[3] and len(full[3]) == 3
            assert full[3][0] == full[3][1] >= 3 and full[3][2] < 3
            assert roster[str(t)][1][full[3][0] - 3] == u
            assert roster[str(t)][0][full[3][2]] == (
                32670721 if sign == 1 else 32676887
            )
            assert full[4] == [(0, 2), (1, 6)] and turned[4] == [(0, 1), (0, 4)]
            assert turned[1] == (sparse({s: -sign, u: sign, t: sign}), {t: 1})
            assert turned[0][-1][0] == turned[1][0]
            assert (turned[2][u, s], turned[2][s, u], turned[2][u, t]) == (1, 0, 2)
            assert blank[0][-1][0] == {} and source[0][-1][0] == {s: sign % 3}
            assert pump[0][-1][0] == sparse({s: -sign, u: -sign, t: -sign})
            assert pump[1] is None and source[1] is None and blank[1] is None
            matched = {
                v: full[0][-1][0].get(v, 0) - pump[0][-1][0].get(v, 0)
                for v in (s, u, t)
            }
            assert sparse(matched) == sparse({s: sign, u: sign, t: -sign})
    assert len(data["cases"]) == 20
    print("20 exposures. Both signs, two priorities, five settings.")
    print(
        "Target credit two, complete signed wake, matched pump and guide controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
