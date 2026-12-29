"""Recover every localized job, exterior deposit and joint purchase independently."""

from collections import Counter
from pathlib import Path
import gzip, json

HERE = Path(__file__).resolve().parent
EXTRA = {
    "base": {},
    "source": {4: 6},
    "one": {5: 6},
    "two": {6: 6},
    "four": {8: 6},
    "split": {4: 3, 8: 3},
}


def decode(chart, raw):
    issue, receipt = Counter(), Counter()
    local = {int(u): bytes.fromhex(w) for u, w in raw.items()}
    for u, words in local.items():
        previous = None
        for w in words:
            assert w < 6
            if w < 3:
                assert previous is None or w == (previous + 1) % 3
                previous = w
                issue[u, chart[u][0][w]] += 1
            else:
                receipt[chart[u][1][w - 3], u] += 1
    assert issue == receipt
    return issue, local


def sell(chart, outer, holdings, prices):
    actual, raw = decode(chart, prices["words"])
    assert actual == Counter({(u, v): 12 for u in outer for v in chart[u][0]})
    funds = Counter()
    stock = holdings.copy()
    predicted = {u: bytearray() for u in raw}
    for u, bid in zip(outer, prices["bids"], strict=True):
        # Earlier buyers' payments can themselves finance this offer.
        cost = max(0, 37 - stock[u])
        assert cost == bid
        funds[u] = cost
        stock[u] += cost
        first = next(x for x in raw[u] if x < 3)
        for j in range(36):
            assert stock[u] >= 2
            door = (first + j) % 3
            v = chart[u][0][door]
            predicted[u].append(door)
            predicted[v].append(3 + chart[v][1].index(u))
            stock[u] -= 1
            stock[v] += 1
    assert raw == predicted
    return funds.total()


def audit(level, data):
    path, pockets = data["path"], data["pockets"]
    chart = {int(u): r for u, r in data["chart"].items()}
    assert len(path) == len(set(path)) == 31 and len(set(pockets)) == 2
    for i, u in enumerate(path):
        assert set(chart[u][0]) & set(path) == {
            path[k] for k in (i - 1, i + 1) if 0 <= k < 31
        }
    assert all(
        set(chart[u][0]) & set(path) == {path[i]}
        for u, i in zip(pockets, (11, 19), strict=True)
    )
    answers = {}
    for status, pane in data["panels"].items():
        on = status == "on"
        assert status in ("on", "off")
        live = pockets if on else pockets[:1]
        workers = path + live
        outer = sorted({v for u in workers for v in chart[u][0]} - set(workers))
        assert pane["outer"] == outer and pane["workers"] == workers
        base = sell(chart, outer, Counter(), pane["reference"])
        readings = {}
        for label, add in EXTRA.items():
            row = pane["cases"][label]
            expected = {u: 9 + add.get(i - 15, 0) for i, u in enumerate(path)}
            expected.update({u: expected[path[i]] // 3 for u, i in zip(live, (11, 19))})
            paid, records = decode(chart, row["science"])
            for u in workers:
                outside = next(v for v in chart[u][0] if v not in path)
                first = next(w for w in records[u] if w < 3)
                assert first == (chart[u][0].index(outside) + 1) % 3
            assert paid == Counter(
                {(u, v): t for u, t in expected.items() for v in chart[u][0]}
            )
            local_grants = Counter(dict(zip(path, row["admissions"], strict=True)))
            holdings = Counter()
            for u, words in records.items():
                n = local_grants[u] + int(u in workers)
                for w in words:
                    if w < 3:
                        assert n >= 2
                        n -= 1
                    else:
                        n += 1
                holdings[u] = n
            assert all(holdings[u] == 1 for u in workers)
            exits = Counter(v for u, v in paid.elements() if v in outer)
            assert all(holdings[u] == exits[u] for u in outer)
            assert local_grants.total() == exits.total()
            assert all(
                local_grants[u]
                == 3 * expected[u] - sum(expected.get(v, 0) for v in chart[u][0])
                for u in workers
            )
            closing = sell(chart, outer, holdings, row["sale"])
            assert base - closing == exits.total()
            readings[label] = (local_grants.total(), closing)
        answers[status] = readings
        assert readings["base"][0] == 291 + 3 * (not on)
        for name, add in EXTRA.items():
            delta = sum(add.values()) - (add.get(4, 0) // 3 if on else 0)
            assert readings[name][0] - readings["base"][0] == delta
            assert readings["base"][1] - readings[name][1] == delta
    return answers


def audit_replay(answers):
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "localized-turn-work" and deck["rows"] == ["OW-31"]
    cells = [[v["value"] for v in frame["values"]] for frame in deck["frames"]]
    large = answers["202"]

    def joined(values):
        return " / ".join(map(str, values))

    def deltas(row):
        return joined(
            row[k][0] - row["base"][0] for k in ("source", "one", "two", "four")
        )

    def basket(row):
        return joined(row[k][1] for k in ("base", "source", "four"))

    source = large["on"]
    assert cells[0] == [
        deltas(source),
        deltas(large["off"]),
        str(source["split"][0] - source["base"][0]),
    ]
    balances = (
        source["four"][0] - source["source"][0],
        source["source"][1] - source["four"][1],
    )
    assert cells[1] == [basket(source), basket(answers["3"]["on"]), joined(balances)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with gzip.open(HERE / "books.json.gz") as f:
        archive = json.load(f)
    answers = {level: audit(level, d) for level, d in archive.items()}
    audit_replay(answers)
    for level, panels in answers.items():
        print(level, panels)
