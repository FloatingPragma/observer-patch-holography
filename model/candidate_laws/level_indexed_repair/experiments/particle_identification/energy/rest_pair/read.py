"""Replay the bilateral payments. Infer each price from W's own receipts."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B, M, W, K, PAYEE = 32676894, 32674330, 32674307, 32674310, 32674309, 32674305
DONORS = {"A": 32670726, "B": 32674318}
PROBES = [32676891, 32674325]
INPUT = {
    "": [],
    "A": [DONORS["A"]],
    "B": [DONORS["B"]],
    "AB": list(DONORS.values()),
    "AA": [DONORS["A"]] * 2,
    "BB": [DONORS["B"]] * 2,
    "substitute": [A, B],
    "overload": [A, A],
}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read(roster, opening, grants, book, lane=0):
    """Check ordinary lane service on the enrolled active contacts."""
    stock = Counter({u: t[0] for u, t in opening.items()})
    hand = {u: t[1] for u, t in opening.items()}
    count = sum(stock.values()) + len(grants)
    stock.update(grants)
    words = defaultdict(bytearray)
    quiet = 0
    while quiet < 2:
        incoming = defaultdict(list)
        for u in tuple(stock):
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                j = hand.get(u, 0)  # Spare contacts start vacant, door zero.
                v = roster[u][0][j]
                assert v % 2 != u % 2 and v in roster
                words[u].append(j)
                incoming[v].append(roster[v][1].index(u))
                stock[u] -= 1
                hand[u] = (j + 1) % 3
        for v, doors in incoming.items():
            assert len(doors) == len(set(doors))
            words[v].extend(3 + j for j in sorted(doors))
            stock[v] += len(doors)
        quiet = 0 if incoming else quiet + 1
        lane = 1 - lane
    assert all(n in (0, 1) for n in stock.values())
    assert sum(stock.values()) == count
    assert book == {str(u): w.hex() for u, w in words.items()}
    return {u: (stock[u], hand.get(u, 0)) for u in set(stock) | set(hand)}


def incoming(roster, station, *books):
    return [
        roster[station][1][k - 3]
        for b in books
        for k in bytes.fromhex(b.get(str(station), ""))
        if k >= 3
    ]


def payment(roster, row):
    """Hide all source and trap records. Only W's door sequence and the scan order are needed."""
    hits = []
    for job, close in row["tests"]:
        heard = incoming(roster, W, row["probe"], job, close)
        assert heard[-1] == K and all(u == M for u in heard[:-1])
        hits.append(len(heard) > 1)
    assert hits == sorted(hits) and hits[-1]
    return hits.index(True)


def trace(roster, initial, row, label, paid, q):
    rested = read(roster, initial, INPUT[label], row["capture"])
    if paid:
        for u in (A, B):
            trials = row["prices"][str(u)]
            for i, words in enumerate(trials, 1):
                read(roster, rested, [u] * i, words)
            first = next(i for i, book in enumerate(trials, 1) if str(u) in book)
            assert first == 2 - rested[u][0]
            if label in ("", "A", "B", "AB"):
                side = "A" if u == A else "B"
                assert first == 2 - int(side in label)
                assert rested[u][1] == initial[u][1]
                assert (q[u] * (2 - first)) % 3 == (2 if side in label else 0)
    load_state = read(roster, rested, PROBES if paid else [A, B], row["probe"])
    for p, (job, close) in enumerate(row["tests"]):
        bid = read(roster, load_state, [M] * p, job)
        read(roster, bid, [K], close)
    return load_state


def completed(roster, state, row, key, paid, order):
    stages = [row["capture"], row["probe"]]
    if paid:
        assert [c for c, _ in row["late"]] == [c for c in order if c not in key]
        for c, words in row["late"]:
            state = read(roster, state, [DONORS[c]], words)
            stages.append(words)
        state = read(roster, state, [K], row["spent"])
        stages.append(row["spent"])
        assert incoming(roster, W, *stages) == [M, K]
        assert incoming(roster, PAYEE, *stages) == [W]
    else:
        state = read(
            roster, state, [u for c, u in DONORS.items() if c not in key], row["late"]
        )
        stages.append(row["late"])
    full = {
        u: b"".join(bytes.fromhex(book.get(str(u), "")) for book in stages)
        for u in roster
    }
    return state, full


def verify(data, paid):
    cal = run_path(str(HERE.parents[1] / "charge/read.py"))
    reference = load(cal["HERE"] / "books.json.gz")
    q, _ = cal["calibrate"](reference)
    assert all(q[u] == 2 for u in (*DONORS.values(), A, B))
    assert len(data) == 2
    for rev, panel in enumerate(data):
        roster = {int(u): v for u, v in panel["roster"].items()}
        for u, (edges, intake) in roster.items():
            assert edges == reference["rosters"][0][str(u)][0]
            assert intake == sorted(edges, reverse=not rev)
        order = "BA" if rev else "AB"
        assert set(panel["tests"]) == (
            {"normal", "resident"} if paid else {"normal", "left", "right", "divert"}
        )
        for cut, run in panel["tests"].items():
            rows = run["rows"]
            values = {label: payment(roster, row) for label, row in rows.items()}
            print("paid" if paid else "local", int(rev), cut, values)
            initial = {int(k): tuple(v) for k, v in run["first"].items()}
            assert all(
                initial[u][0]
                == int(u not in {A, B, W} and (u != M or cut == "resident"))
                for u in initial
            )
            assert initial[M][1] == 1 and roster[M][0][1] == W
            after = {
                k: trace(roster, initial, row, k, paid, q) for k, row in rows.items()
            }
            if cut in ("left", "right", "divert"):
                assert values == {"AB": 1}
                witness = {"left": 32676871, "right": 32674317, "divert": 32674404}[cut]
                assert after["AB"][witness][0] == 1
                continue
            keys = ["", "A", "B", "AB"]
            prices = [values[k] for k in keys]
            if cut == "resident":
                assert prices == [1, 0, 0, 0]
                assert prices[0] - prices[3] != 2 * (prices[0] - prices[1])
                continue
            assert prices == [2, 1, 1, 0]
            # Single A calibrates the price contrast, before inspecting either held result.
            gain = 511 // (prices[0] - prices[1])
            assert gain * (prices[0] - prices[2]) == 511
            assert gain * (prices[0] - prices[3]) == 1022
            for k in keys:
                assert len(incoming(roster, M, rows[k]["probe"])) == 2 - values[k]
                assert str(PAYEE) in rows[k]["tests"][values[k]][1]
            if not paid:
                assert values["AA"] == values["BB"] == 1
            else:
                assert values["substitute"] == 0 and values["overload"] == 1
                assert rows["substitute"]["probe"] == rows["AB"]["probe"]
                assert rows["substitute"]["capture"] == {}
                assert incoming(roster, M, rows["overload"]["capture"]) != []
            terminal = {
                k: completed(roster, after[k], rows[k], k, paid, order) for k in keys
            }
            state, full = terminal[""]
            for k in keys:
                other, words = terminal[k]
                assert state == other
                assert all(Counter(full[u]) == Counter(words[u]) for u in roster)
                if paid:
                    differing = {u for u in roster if words[u] != full[u]}
                    assert differing == (
                        {v for c, v in zip("AB", (A, B), strict=True) if c in k}
                        | ({M} if k == order[1] else set())
                    )
                    assert len(rows[k]["late"]) == values[k]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "books.json.gz"), False)
    verify(load(HERE / "paid.json.gz"), True)
