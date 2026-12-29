"""Read the two addressed outputs from their confirming payers and local marks."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
PAIR = (
    LAW
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products"
)
GATES = (33358338, 32674307)
STOP = (33358343, 32674310)
MARK = (33358348, 33358340, 33363996, 32674317, 32674309, 32676893)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def verify_window(words, chart, drains, reverse):
    sent, received, incoming = Counter(), Counter(), defaultdict(list)
    lost = Counter()
    for home, tape in words.items():
        u = int(home)
        senders = sorted((v for v in chart[u] if v not in drains), reverse=not reverse)
        for entry in bytes.fromhex(tape):
            side = entry & 7
            if side < 3:
                v = chart[u][side]
                if v in drains:
                    lost[u, v] += 1
                else:
                    sent[u, v, entry >> 3] += 1
            else:
                v = senders[side - 3]
                received[v, u, entry >> 3] += 1
                incoming[u].append(v)
    assert sent == received
    return sent, incoming, lost


def measure():
    data = load(HERE / "books.json.gz")
    original = load(PAIR / "books.json.gz")
    charts = {int(u): vs for u, vs in data["chart"].items()}
    drains = set(data["drains"])
    outputs = [u for gate in GATES for u in charts[gate]]
    assert len(set(outputs)) == len(set(MARK)) == 6
    readings, ledgers, dates = {}, {}, {}
    for key, windows in data["experiments"].items():
        priority, settings, origin, mode = key.split("/")
        reverse = bool(int(priority))
        enrolled = [int(v) for v in settings]
        if origin == "pair":
            first = defaultdict(str)
            for row in original["groups"][int(priority)]["cases"]["2/pair"]["cuts"]:
                for u, words in row["entries"].items():
                    first[u] += words
            assert dict(first) == windows[0][1]
        occupancy = [int(origin in ("pair", "both", k)) for k in ("left", "right")]
        stock = Counter([*original["ring"], *GATES, *MARK])
        books = defaultdict(list)
        series = []
        assert len(windows) == 7
        for j, (grants, words) in enumerate(windows):
            sent, incoming, lost = verify_window(words, charts, drains, reverse)
            assert lost == (Counter({(33358340, 33358365): 1}) if j == 6 else {})
            stock.update(grants)
            for (u, v, _), n in sent.items():
                stock[u] -= n
                stock[v] += n
            for (u, _), n in lost.items():
                stock[u] -= n
            assert all(n >= 0 for n in stock.values())
            if j == 0:
                assert [stock[s] for s in STOP] == occupancy
            if j == 1:
                assert len(grants) == 6 and [stock[g] for g in GATES] == [1, 1]
                for k, g in enumerate(GATES):
                    assert [stock[u] for u in charts[g]] == [
                        1 + (occupancy[k] if u == STOP[k] else 0) for u in charts[g]
                    ]
            for u, senders in incoming.items():
                books[u].extend(senders)
            series.append(sent)
        decoded = []
        local_dates = []
        for k, g in enumerate(GATES):
            hits = []
            for side, u in enumerate(charts[g]):
                local = books[u]
                dates_u = [
                    pos for pos, v in enumerate(local, 1) if v == MARK[3 * k + side]
                ]
                assert len(dates_u) == 2
                a, b = dates_u
                # Other pre-mark credits, including controller payments, are discarded.
                hits.append(local[a : b - 1].count(g))
                local_dates.append((a, b))
            assert hits == [
                occupancy[k] * int(side == enrolled[k]) for side in range(3)
            ]
            decoded.append(hits.index(1) if sum(hits) else None)
            assert (
                sum(n for (u, v, _), n in series[4].items() if u == STOP[k] and v == g)
                == occupancy[k]
            )
        readings[key] = tuple(decoded)
        dates[key] = local_dates
        ledgers[key] = windows[2:]
    assert len(readings) == 2 * 9 * 6
    for pr in range(2):
        origin_counts = {
            label: Counter() for label in ("pair", "both", "left", "right", "blank")
        }
        for a in range(3):
            for b in range(3):
                root = f"{pr}/{a}{b}/"
                for label, table in origin_counts.items():
                    table[readings[root + label + "/paid"]] += 1
                # Fixed continuation matches every local suffix, including the closers.
                assert ledgers[root + "pair/paid"] == ledgers[root + "pair/preset"]
                assert ledgers[root + "pair/paid"] == ledgers[root + "both/paid"]
        assert [len(t) for t in origin_counts.values()] == [9, 9, 3, 3, 1]
    return {label: len(table) for label, table in origin_counts.items()}, dates[
        "0/00/pair/paid"
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the paid records.")
    answers, brackets = measure()
    print("108 native trials. Distinguishable outputs by preparation:", answers)
    print("Both direct fills and preset continuations matched every later word.")
    print("Output clock brackets at settings (0,0) on the released pair:", brackets)
