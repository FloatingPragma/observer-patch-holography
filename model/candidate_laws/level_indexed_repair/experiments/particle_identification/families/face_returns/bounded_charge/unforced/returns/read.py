"""Reconstruct the local signed readings and three directed bills from bilateral tickets."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))


def representative(x):
    return (x + 1) % 3 - 1


def table(bids, u, neighbor, ids, rows):
    assert len(bids) == 4
    prices = [None] * 3
    hand = None
    for bid, batch in enumerate(bids):
        for j, (source, target, w, receipt, issue, credit) in enumerate(batch):
            door = w % 8
            assert ids[source] == u and ids[target] == neighbor[door]
            assert 0 <= door < 3 and receipt % 8 - 3 == sorted(rows[ids[target]]).index(
                u
            )
            assert w >> 3 == receipt >> 3 and issue > 0 and credit > 0
            if hand is None:
                hand = door
            assert door == (hand + j) % 3
            if prices[door] is None:
                prices[door] = bid
        if bid < 3:
            assert (
                batch == bids[bid + 1][: len(batch)]
                and len(bids[bid + 1]) == len(batch) + 1
            )
    assert set(prices) == set(range(min(prices), min(prices) + 3))
    stock = 2 - min(prices)
    assert stock in (1, 2)
    return stock, hand, prices


def census(entries, ids, q):
    all_three = []
    for seed, entry in sorted(entries.items()):
        track = [ids[t[0]] for t in entry["lastWalk"]]
        local = {track[0]: q[track[0]]}
        seen = defaultdict(set)
        for i, u in enumerate(track):
            if i:
                prev = track[i - 1]
                local[prev] = representative(local.get(prev, 0) - q[u])
                local[u] = representative(local.get(u, 0) + q[u])
            seen[u].add(local.get(u, 0))
        if any(len(signs) == 3 for signs in seen.values()):
            all_three.append(int(seed))
    assert set(all_three) == set(range(1477, 1493)) - {1487, 1489, 1492}
    return all_three


def retained(entry, ids, rows, q):
    """Check four local charge differences before the unit exits, then price them at later gates."""
    panel = OLD["load"](HERE / "trail.json.gz")
    members = (3048, 3227, 2877, 3225)
    walk = entry["lastWalk"]
    assert [ids[t[0]] for t in walk[247:254]] == [
        3048,
        3227,
        3048,
        2877,
        3048,
        3225,
        3046,
    ]
    assert not {ids[t[0]] for t in walk[253:]} & set(members)
    # The sole payer throughout this closed prefix is inside the panel.
    assert all(ids[t[0]] in members and ids[t[1]] in members for t in walk[247:252])
    baseline = {}
    expected = {247: (0, 0, 0, 0), 249: (1, -1, 0, 0), 251: (-1, -1, -1, 0)}
    dates = [247, 249, 251, 252, 253, 349, 782, len(walk)]
    assert set(map(int, panel)) == set(dates)
    for j in dates:
        books = panel[str(j)]
        holder = ids[walk[j][0]] if j < len(walk) else None
        assert set(map(int, books)) == set(members) | (
            {holder} if holder is not None else set()
        )
        delta = {}
        for k, (price, ticket) in books.items():
            u = int(k)
            assert price == int(u != holder)
            src, v, w, rec, issue, got = ticket
            assert ids[src] == u and rows[u][w % 8] == ids[v] and issue > 0 and got > 0
            assert rec % 8 == 3 + sorted(rows[ids[v]]).index(u) and rec >> 3 == w >> 3
            if u == holder:
                assert ticket == walk[j]
            value = (2 - price) * q[u] + sum(
                q[u] - q.get(v, 0) for v in rows[u][: w % 8]
            )
            if j == 247:
                baseline[u] = value
            if u in members:
                delta[u] = representative(value - baseline[u])
        assert tuple(delta[u] for u in members) == expected.get(j, (0, -1, -1, -1))
    assert all(
        panel[str(j)]["3048"][1][4] == panel["252"]["3048"][1][4]
        for j in dates
        if j >= 252
    )
    print(
        "Four-station differences: dipole, three equal residues, then three separate one-grant sites through collection."
    )


def verify():
    names, rows, q, _ = OLD["PROFILE"]["study"]()
    ids = {str(2 * h + i): 2 * j + i for j, h in enumerate(names) for i in (0, 1)}
    entries = OLD["load"](OLD["UN"] / "seeds202.json.gz")
    entries["1477"] = OLD["load"](
        OLD["PI"] / "joint/pair_line/return_scan/natural/books.json.gz"
    )["202"]
    retained(entries["1480"], ids, rows, q)
    experiments = OLD["load"](HERE / "books.json.gz")
    assert set(experiments) == {"1477", "1480", "1481"}
    for seed, record in sorted(experiments.items()):
        u = ids[record["station"]]
        near = rows[u]
        (qv,) = set(q[v] for v in near)
        assert (u, q[u], qv) == {
            "1477": (651, 1, 0),
            "1480": (3048, 0, -1),
            "1481": (1500, -1, 0),
        }[seed]

        def signed(n, k):
            return n * q[u] + sum(q[u] - q[v] for v in near[:k])

        base, h, _ = table(record["quiet"], u, near, ids, rows)
        assert base == 1
        quiet = signed(base, h)
        dates = []
        signs = []
        contrasts = []
        words = entries[seed]["lastWalk"]
        read = {
            int(j): table(bids, u, near, ids, rows)
            for j, bids in record["cuts"].items()
        }
        for j in record["returns"]:
            before, at, after = (read[i] for i in (j - 1, j, j + 1))
            assert (before[0], at[0], after[0]) == (1, 2, 1)
            assert before[1] == at[1] and after[1] == (at[1] + 1) % 3
            assert before[2] == [p + 1 for p in at[2]]
            assert record["cuts"][str(j)][0] == [words[j]]
            assert ids[words[j - 1][1]] == u
            dates.append(words[j - 1][5])
            sb, sa, sd = [
                representative(signed(n, k) - quiet) for n, k, _ in (before, at, after)
            ]
            assert representative(sa - sb) == q[u] and representative(sd - sa) == -qv
            signs.append(sa)
            p = at[2]
            contrasts.append([p[0] - p[2], p[1] - p[2]])
        a, b, c = contrasts
        det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        assert abs(det) == 9 and set(signs) == {-1, 0, 1}
        if seed == "1480":
            assert dates == [769, 770, 771] and signs == [0, 1, -1]
        print(seed, u, dates, signs, contrasts, "determinant", det)
    print(
        "All three signed readings at the same holder on",
        len(census(entries, ids, q)),
        "of 16 natural tails.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
