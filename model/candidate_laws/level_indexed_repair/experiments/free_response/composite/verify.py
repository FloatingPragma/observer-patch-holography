"""Read the paid tickets, blind to the native service and its counters."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[1] / "particle_identification/charge"
lab = runpy.run_path(str(CHARGE / "transfer/second/extension/check.py"))
book, panel, contacts, working = (lab[k] for k in ("book", "panel", "contacts", "working"))
Q, OFFSETS = lab["calibrate"](book(CHARGE / "books.json.gz"))
guides = runpy.run_path(str(HERE / "guides.py"))["guides"]


def inspect(group, roster, arm, batches):
    w, u, v, z, x, a, b, c, n, y = group
    s = Q[x]
    exit_site, = set(contacts(x)) - {u, y}
    edges = {w: z if arm == "neutral" else u, u: w, v: a, z: n, a: b,
             b: c, c: u, n: y, y: x, x: exit_site}
    gap = {"gap_a": a, "gap_n": n}.get(arm)
    opening = {i: (int(i != gap), contacts(i).index(j)) for i, j in edges.items()}
    funding = {"neutral": [[u, v]], "serial": [[w], [w]]}.get(arm, [[w, w]])
    assert [batch["grants"] for batch in batches] == funding
    stock = Counter({i: m for i, (m, _) in opening.items()})
    hands = {i: k for i, (_, k) in opening.items()}
    traffic, credits = Counter(), Counter()
    books = defaultdict(list)
    ledger = Counter()
    snapshots = []

    def observe(rows):
        prices = panel(rows, roster, traffic, credits)
        assert set(prices) == set(group)
        signed = {}
        for i, (count, k) in prices.items():
            assert (count, k) == (stock[i], hands[i])
            old, first = opening[i]
            offset = OFFSETS.get(i, (0, 0, 0))
            value = (Q.get(i, 0) * (count - old) + offset[k] - offset[first]) % 3
            if value:
                signed[i] = value
        assert signed == {i: t % 3 for i, t in ledger.items() if t % 3}
        return signed

    for batch in batches:
        observe(batch["cold"])
        for i in batch["grants"]:
            stock[i] += 1
            ledger[i] += Q.get(i, 0)
        observe(batch["admission"])
        for cut in batch["cuts"]:
            paid, received = Counter(), Counter()
            for key, words in cut["entries"].items():
                i = int(key)
                doors, payers = roster[key]
                for mark in bytes.fromhex(words):
                    assert 0 <= mark < 6
                    if mark < 3:
                        assert stock[i] > 1 and hands[i] == mark
                        hands[i] = (mark + 1) % 3
                        j = doors[mark]
                        stock[i] -= 1
                        books[i].append(("out", j))
                        paid[i, j] += 1
                    else:
                        j = payers[mark - 3]
                        credits[i] += 1
                        stock[i] += 1
                        books[i].append(("in", j))
                        received[j, i] += 1
            assert paid and paid == received
            traffic.update(paid)
            for (i, j), count in paid.items():
                price = Q.get(j, 0) * count
                ledger[i] -= price
                ledger[j] += price
            sign = observe(cut["panel"])
            work = {i: m - 1 for i, m in stock.items() if m > 1}
            if any(j == x for i, j in paid):
                snapshots.append((sign, work, traffic.copy()))
                assert [line[0] for line in cut["panel"][str(x)][:3]] == [
                    max(0, k - work.get(x, 0)) for k in (1, 2, 3)
                ]
        assert all(m <= 1 for m in stock.values())

    tasks = [direction for direction, _ in books[x]]
    if arm in ("pair", "neutral"):
        split = {x: 3 - s, y: 3 - s}
        if arm == "neutral":
            split[w] = 3 - s
        assert len(snapshots) == 1 and snapshots[0][:2] == (split, {x: 2})
        assert tasks == ["in", "in", "out", "out"]
        assert {j for _, j in books[x][:2]} == {u, y}
        assert sign == split
        assert books[x][2:] == [("out", exit_site), ("out", u)]
    elif arm == "serial":
        assert tasks == ["in", "out", "in", "out"]
        assert [work for _, work, _ in snapshots] == [{x: 1}, {x: 1}]
    else:
        assert tasks == ["in", "out"]
        expected = {x: s} if arm == "gap_n" else {u: s, x: s, y: 3 - s}
        assert snapshots[0][:2] == (expected, {x: 1})
    return dict(books=books, traffic=traffic, closing=(stock, hands),
                transfers=snapshots, signed=sign)


def verify():
    data = book(HERE / "books.json.gz")
    groups = list(guides(contacts, Q, working))
    assert len(groups) == 6 and list(map(list, groups)) == data["guides"]
    assert len(data["rosters"]) == 2 and len(data["cases"]) == 12
    assert Counter(Q[g[4]] for g in groups) == {1: 3, 2: 3}
    for index, group in enumerate(groups):
        w, u, v, z, x, a, b, c, n, y = group
        expected = Counter([(w, u), (w, v), (u, w), (v, a), (w, z), (a, b),
                            (z, n), (b, c), (n, y), (c, u), (y, x), (u, x)])
        for priority, roster in enumerate(data["rosters"]):
            for key, (doors, payers) in roster.items():
                assert tuple(doors) == contacts(int(key))
                assert payers == sorted(filter(working, doors), reverse=bool(priority))
            cases = data["cases"][f"{index}/{priority}"]
            assert set(cases) == {"pair", "serial", "neutral", "gap_a", "gap_n"}
            readings = {k: inspect(group, roster, k, case) for k, case in cases.items()}
            pair, serial, neutral = (readings[k] for k in ("pair", "serial", "neutral"))
            assert pair["transfers"][0][2] == expected
            assert pair["closing"] == neutral["closing"] == serial["closing"]
            assert pair["traffic"] == serial["traffic"]
            assert pair["signed"] == serial["signed"]
            for other, changed in ((neutral, {w, u, v}), (serial, {w, x})):
                one, two = pair["books"], other["books"]
                assert {i for i in one.keys() | two.keys() if one[i] != two[i]} == changed
            yield w, x, y, expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(len(list(verify())), "paired transfers and their controls verified")
