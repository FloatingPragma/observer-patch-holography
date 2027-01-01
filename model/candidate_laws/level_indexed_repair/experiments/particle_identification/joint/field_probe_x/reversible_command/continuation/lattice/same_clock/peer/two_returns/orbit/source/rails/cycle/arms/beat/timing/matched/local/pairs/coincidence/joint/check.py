"""Read P's book and count the outcomes of every shorter deferral plan."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "check.py"))
load = Q["load"]
BOOKS = "189d1daf28e949f9edd34ae30e6027af4ca8290680b1a40353bc74af76b28b6a"
PLAN = ((2, 11), (3, 10), (4, 10))
XY = Q["XY"]
DOORS = Q["SEND"]
FIRST = [d.index(a) for d, a in zip(DOORS, Q["AIMS"], strict=True)]
LANES = ([i for i in range(20) if i not in Q["PEERS"]], Q["PEERS"])


def forecast(stock, xy, holds):
    """Count the first seven reports. Every P and H turn is fully funded."""
    left = [n - 1 for n in stock] + [0]
    issued = [0] * 20

    def pay(u):
        assert left[u] > 0
        v = DOORS[u][(FIRST[u] + issued[u]) % 3]
        issued[u] += 1
        left[u] -= 1
        left[v] += 1

    for u in Q["command"](xy + "E"):
        pay(u)
    dates = []
    for n in range(1, 8):
        for lane in LANES:
            # A payment can never supply a payer in this same lane.
            for u in lane:
                if (n, u) not in holds:
                    for _ in range(min(left[u], 3)):
                        pay(u)
            if 0 in lane:
                dates.append(left[1] + issued[1] - (stock[1] - 1))
        assert issued[0] == issued[1] == 3 * n
    return tuple(dates), tuple(issued)


def lower_bound(stock):
    """All fixed choices of zero, one or two missed opportunities."""
    options = list(product(range(1, 5), range(6, 20)))
    count = Counter()
    for size in range(3):
        for holds in combinations(options, size):
            panels = [forecast(stock, xy, holds) for xy in XY]
            assert len({issued for _, issued in panels}) == 1
            count[len(set(panels))] += 1
    assert count == {1: 25, 2: 1482, 3: 90}, count
    print("Distinct complete P records for plans of length up to two", dict(count))


def check(lab, baseline, rows):
    Q["layout"](lab)
    assert set(rows) == {"".join(t) for t in product("01", repeat=5)}
    for key, row in rows.items():
        xy, flags = key[:2], key[2:]
        x, y = map(int, xy)
        holds = tuple(h for h, f in zip(PLAN, flags, strict=True) if f == "1")
        ref = baseline[xy + "E"]
        if not holds:
            assert row["words"] == ref["words"] and row["1"] == ref["1"]
        assert row["words"][0] == baseline["00E"]["words"][0]
        for w, old in zip(row["words"], ref["words"], strict=True):
            assert [k for k in bytes.fromhex(w) if k < 3] == [
                k for k in bytes.fromhex(old) if k < 3
            ]
        dates, _ = forecast(lab["stock"], xy, holds)
        direct = [Q["PAIR"]["contact"](lab, row, 1, i) for i in range(1, 8)]
        assert tuple(d for _, d in direct) == dates
        # Match P's reports to H's local payment by its directed ordinal.
        p_door = lab["near"][1].index(lab["ids"][0])
        known, received, batches = [], [], []
        for w in bytes.fromhex(row["words"][1]):
            if w >= 3:
                received.append(lab["ids"].index(lab["priority"][1][w - 3]))
            elif w == p_door:
                batches.append(sorted(received))
                received = []
                known.append(sum(map(len, batches)))
                if len(known) == 7:
                    break
        assert tuple(known) == dates
        assert batches[4] == ([0, 8] if flags == "111" and x == 0 else [0, 6, 8])
        assert direct[1] == (4, 4 + int(x == y))
        assert direct[4] == (9, 10 + x if flags == "111" else 11)
        # Every indirect update into P comes from P's own branch.
        # Check the entire record, even after the two readings.
        prediction = ref["1"][0][:]
        prediction[8 : direct[5][0] - 1] = [direct[4][1]] * (direct[5][0] - 9)
        assert prediction == row["1"][0]
        if flags == "111":
            first = direct[4][1] - 10
            second = first if direct[1][1] == 5 else 1 - first
            assert f"{first}{second}" == xy


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    labs = load(HERE.parent / "books.json.gz", Q["BOOKS"])
    prior = load(HERE.parent / "probes.json.gz", Q["PROBES"])
    archive = load(HERE / "books.json.gz", BOOKS)
    assert len(archive) == 8
    for lab, baseline, rows in zip(labs, prior, archive, strict=True):
        check(lab, baseline, rows)
    for u, lane in enumerate(LANES):
        assert all(v in LANES[1 - u] or v == 20 for i in lane for v in DOORS[i])
    for fuel in (32, 1024):
        stock = next(lab["stock"] for lab in labs if lab["fuel"] == fuel)
        lower_bound(stock)
    print(
        "256 releases. P4 gives equality. P9 gives the first side under all three holds."
    )
