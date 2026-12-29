"""Replay both ends of the ruler and follow the unassisted B/C job through them."""

from fractions import Fraction as F
import gzip
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CARRIER = run_path(str(HERE.parent / "carrier/read.py"))
flight = CARRIER["flight"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def counts(books, roster, members, meters):
    assert set(books) == set(meters)
    paid = {}
    received = {}
    totals = {}
    for h, book in books.items():
        doors = [bytearray() for _ in range(6)]
        hand = meters[h][0]
        for entry in bytes.fromhex(book):
            label, operation = divmod(entry, 8)
            doors[operation].append(label)
            if operation < 3:
                assert operation == hand
                hand = (hand + 1) % 3
        totals[h] = sum(len(v) for v in doors[:3])
        for i, peer in enumerate(roster[h]["doors"]):
            if peer is not None:
                paid[int(h), peer] = doors[i]
        for i, peer in enumerate(roster[h]["incoming"]):
            if peer is not None:
                received[peer, int(h)] = doors[3 + i]
    for u in members:
        for v in roster[str(u)]["doors"]:
            if v is not None:
                assert paid[u, v] == received[u, v] and paid[v, u] == received[v, u]
    return totals


def calibration(survey, members, chart):
    meters = survey["local"]
    quiet = counts(survey["blank"], chart, members, meters)
    squared = {}
    for value, purchases in survey["columns"].items():
        N = int(value)
        assert set(map(int, purchases)) == set(members)
        cols = {}
        for h, books in purchases.items():
            paid = counts(books, chart, members, meters)
            cols[int(h)] = {int(j): n - quiet[j] for j, n in paid.items()}
            assert min(cols[int(h)].values()) >= 0
        squared[N] = {
            (u, v): F(cols[u][u] + cols[v][v] - cols[u][v] - cols[v][u], 3 * N)
            for u in members
            for v in members
        }
        assert all(n == 0 if u == v else n > 0 for (u, v), n in squared[N].items())
    return squared


def root_lo(x, scale=10**10):
    return F(isqrt((x.numerator * scale**2) // x.denominator), scale)


def measure():
    data = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "carrier/books.json.gz")
    members, chart = data["members"], data["roster"]
    b, c = data["sources"]
    assert [b, c] == parent["sources"]
    result = {}
    for label, frames in data["rows"].items():
        arm, g, caller = label.split("/")
        caller = int(caller)
        old = parent["rows"][arm]["modes"]["route"]
        if g != "0":
            old = old["guides"][g]
        source = old["arms"][str(caller)]
        ref = None
        positions = []
        head = caller
        tick = []
        for i, frame in enumerate(frames):
            if i:
                transfers = flight(head, dict(words=frame["leg"], loss=0), chart, [])
                assert len(transfers) == 1
                u, v, tag = transfers[0]
                assert u == head and tag & 16
                head = v
            else:
                assert not frame["leg"]
            positions.append(head)
            meters = frame["survey"]["local"]
            cut = source["cuts"][i]
            for h in (20, 23, b, c):
                assert meters[str(h)][1] == cut["book"][str(h)][0]
            tick.append(meters[str(caller)][1])
            quoted = tuple(
                CARRIER["price"](h, cut["prices"][str(h)], parent["roster"])
                for h in (b, c)
            )
            assert (
                quoted
                == {"B3": (1, 2), "B2": (1, 2), "C3": (2, 1), "blank": (2, 2)}[arm]
            )
            measured = calibration(frame["survey"], members, chart)
            if ref is None:
                ref = measured
            else:
                assert measured == ref
        assert len(positions) == 3
        if arm == "B3" and g in ("0", "115"):
            assert positions == [caller, 43 - caller, caller] and tick == [1, 1, 2]
        result[label] = {
            N: {h: tuple(d[u, h] for u in positions) for h in (b, c)}
            for N, d in ref.items()
        }
        if label == "B3/0/20":
            law = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
            ruler = (
                law
                / "experiments/particle_identification/propagation/ordinary_front/single_issue/unprepared/concurrent_clock/segment/range/read.py"
            )
            pivots = run_path(str(ruler))["euclidean_pivots"]
            for dose, squared in ref.items():
                basis = pivots([b, 20, 23, 115, 124], lambda u, v: squared[u, v])
                assert len(basis) == 4 and all(x > 0 for x in basis)
                assert squared[20, 23] == {24: F(2, 3), 96: F(191, 288)}[dose]
                print(
                    f"{dose}-grant ruler: the five landmarks have four positive Euclidean Gram pivots."
                )
    return result, b, c


def report(result, b, c):
    forward = result["B3/0/20"][96][b]
    reverse = result["B3/0/23"][96][b]
    assert forward == (F(347, 288), F(61, 48), F(347, 288))
    assert reverse == (F(61, 48), F(43, 36), F(61, 48))
    for N in (24, 96):
        for guide in (0, 115):
            f = result[f"B3/{guide}/20"][N][b]
            r = result[f"B3/{guide}/23"][N][b]
            assert f[0] == f[2] < f[1] and r[1] < r[0] == r[2]
        g = result["B3/23/20"][N][b]
        assert g[0] > g[1] > g[2]
    assert result["B3/23/20"][96][b] == (F(347, 288), F(143, 144), F(2, 3))
    assert result["C3/0/20"][96][c] == (F(67, 48), F(53, 36), F(47, 32))
    assert result["blank/0/20"][96][c] == (F(101, 72), F(425, 288), F(47, 32))
    err = F(1, 10**10)
    inward = 8 * (root_lo(forward[1]) - root_lo(forward[0]) - err)
    outward = 8 * (root_lo(reverse[0]) - root_lo(reverse[1]) - err)
    assert inward > F(237206, 10**6) and outward > F(275248, 10**6)
    for name in (
        "B3/0/20",
        "B3/0/23",
        "B3/115/20",
        "B3/23/20",
        "C3/0/20",
        "blank/0/20",
    ):
        print(
            name,
            "squared ranges to B and C:",
            *(tuple(map(str, result[name][96][h])) for h in (b, c)),
        )
    print(
        "In receipt-interval-normalized time, inward and outward radial curvature magnitudes exceed 0.237206 and 0.275248."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report(*measure())
