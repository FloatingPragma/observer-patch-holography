"""Date the actual requests and responses on both clocks during each continuous source history."""

from bisect import bisect_left
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COUNT = run_path(str(HERE.parent / "read.py"))
SOURCE = COUNT["SOURCE"]
EXPECTED = {
    "vacant-occupied-vacant": (0, 1, 0),
    "occupied-vacant-occupied": (1, 0, 1),
    "parked": (0, 0, 0),
}


def read(row, chart, plateaus, repark=False):
    b, c, e, de, dc, sham = row["homes"]
    events, tickets, order = SOURCE["OPT"]["books"](row["prior"], row["words"], chart)
    marks = {e: [], c: []}
    enrolled = set()
    for label, p, q, i, j in row["retired"]:
        assert tickets[p, i] == (q, j) and (p, i) not in enrolled
        enrolled.add((p, i))
        if label == "clock" and (p, q) in ((de, e), (dc, c)):
            marks[q].append((q, j))
    for label, p, q, i, j in row["science"]:
        assert (p, i) not in enrolled and tickets[p, i] == (q, j)
        enrolled.add((p, i))
    assert enrolled == set(tickets)
    assert all(t == sorted(t) and len(t) == 313 for t in marks.values())

    def reading(node):
        return bisect_left(marks[node[0]], node)

    occupied, parked = 0, 0
    days = (2,) if plateaus == (0, 0, 0) else (2, 107, 212)
    if repark:
        days = (2, 106, 107, 211, 212)
    assert [s["mark"] for s in row["switches"]] == list(days)

    def source_price(snapshot):
        b_price, c_price = (len(offers) - 1 for offers in snapshot["bids"])
        assert b_price == 2
        return c_price, snapshot["sham_bid"]

    for entry in row["switches"]:
        assert source_price(entry["before"]) == (2 - occupied, 2 - parked)
        dc, dp = entry["deltas"]
        occupied += dc
        parked += dp
        assert occupied + parked == (0 if repark and entry["mark"] in (106, 211) else 1)
        assert source_price(entry["after"]) == (2 - occupied, 2 - parked)
        for k in ("E_version", "C_version"):
            assert entry["before"][k] == entry["after"][k]
    shots = []
    observations, signals = {}, {}
    assert len(row["episodes"]) == 21
    for i, ep in enumerate(row["episodes"]):
        n = 3 + 15 * i
        occupied = plateaus[i // 7]
        assert ep["index"] == i and ep["start"] == n and ep["stock"] == occupied
        assert (
            source_price(ep["before"])
            == source_price(ep["reset"])
            == (2 - occupied, 1 + occupied)
        )
        series = []
        for key, issuer, receiver in (
            ("request", e, c),
            ("second", e, c),
            ("reply", c, e),
        ):
            p, q, k, j = ep[key]
            assert (p, q) == (issuer, receiver) and tickets[p, k] == (q, j)
            assert events[p, k] // 8 & 8
            endpoints = (p, k), (q, j)
            label = key if i == 0 else f"{key}/{i}"
            observations[label] = tuple(reading(v) for v in endpoints)
            signals[label] = endpoints
            series.extend(endpoints)
        req, acq, coupon, paid, reply, heard = series
        assert [reading(k) for k in (req, acq, coupon, paid)] == [n, n, n + 6, n + 6]
        assert reply > acq and ((reply < paid) == bool(occupied))
        offset = 1 if occupied else 7
        assert (reading(reply), reading(heard)) == (n + offset, n + offset)
        assert [len(p) - 1 for p in ep["reset"]["bids"]] == [2, 1 if occupied else 2]
        shots.append((req, acq, reply, heard))
    assert [len(p) - 1 for p in row["final_bids"]] == [2, 1 if plateaus[-1] else 2]
    # Check pulse spacings directly on both endpoints' own ordered notebooks.
    spacings = []
    for i, (early, late) in enumerate(zip(shots, shots[1:]), 1):
        counts = tuple(
            reading(b) - reading(a) for a, b in zip(early, late, strict=True)
        )
        jump = plateaus[i // 7] - plateaus[(i - 1) // 7]
        predicted = 15 - 6 * jump
        assert counts == (15, 15, predicted, predicted)
        spacings.append(counts[-1])
    # For the plateau and the two changeovers the endpoints are the SAME two C issues.
    # E may not order an individual mark relative to that issue, giving a range.
    for first, last in ((0, 6), (7, 13), (14, 20), (6, 7), (13, 14)):
        p, z = shots[first][2], shots[last][2]
        delta = reading(z) - reading(p)
        bins, lo, hi = COUNT["solve"](order, marks[e], p, z)
        assert (lo, hi) == (delta - 1, delta + 1)
        COUNT["certificate"](order, marks[e], p, z, bins[0][0], bins[1][0])
        assert bins[1][0] - bins[0][0] == delta
    assert SOURCE["fits"](
        (observations, signals, marks, order), 0, F(1, 4), F(1, 2), F(1, 8)
    )
    return tuple(spacings)


def main():
    panel = SOURCE["M"]["load"](HERE / "books.json.gz")
    assert panel["14"]["trials"] == panel["18"]["trials"]
    handled = SOURCE["M"]["load"](HERE / "reparked.json.gz")
    assert handled["14"]["trials"] == handled["18"]["trials"]
    for width, control in handled.items():
        specimen = control["trials"]["blank"]["continuation"]["reparked"]
        parked = panel[width]["trials"]["blank"]["continuation"]["parked"]
        assert all(
            specimen[k] == parked[k] for k in ("science", "words", "prior", "retired")
        )
        assert read(specimen, control["roster"], (0, 0, 0), repark=True) == (15,) * 20
    for trial in panel.values():
        books = trial["trials"]["blank"]["continuation"]
        starts = []
        for row in books.values():
            _, c, e, *_ = row["homes"]
            first = row["switches"][0]["before"]

            def prefix(site, version):
                raw = row["prior"].get(str(site), "") + row["words"][str(site)]
                return raw[: 2 * version]

            starts.append(
                (prefix(e, first["E_version"]), prefix(c, first["C_version"]))
            )
        assert len(set(starts)) == 1
    for name, expected in EXPECTED.items():
        originals = []
        for width, trial in panel.items():
            row = trial["trials"]["blank"]["continuation"][name]
            spacings = read(row, trial["roster"], expected)
            originals.append(spacings)
        assert originals[0] == originals[1]
        print(
            name,
            "E counts between transition receipts",
            spacings[6],
            spacings[13],
            "E between the same two C issues on every 90-mark plateau: 89, 90 or 91",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
