"""Recover one-way pulse spacings from the two signed books and qualify both clocks."""

from bisect import bisect_left
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COUNT = run_path(str(HERE.parent / "read.py"))
SOURCE = COUNT["SOURCE"]


def read(row, chart, name):
    b, c, e, de, dc, sham = row["homes"]
    events, tickets, order = SOURCE["OPT"]["books"](row["prior"], row["words"], chart)
    enrol = {}
    marks = {c: [], e: []}
    by_payer = Counter()
    for label, p, q, i, j in row["retired"]:
        assert tickets[p, i] == (q, j) and (p, i) not in enrol
        enrol[p, i] = label
        if label == "clock":
            assert p in (dc, de)
            by_payer[p, q] += 1
            if (p, q) in ((dc, c), (de, e)):
                marks[q].append((q, j))
        else:
            assert label == "other-door" and p == c and q not in (e, None)
    pulses = []
    for p, q, i, j in row["science"]:
        assert (p, q) == (c, e) and tickets[p, i] == (q, j) and (p, i) not in enrol
        assert events[p, i] // 8 & 16 and events[q, j] // 8 == events[p, i] // 8
        enrol[p, i] = "pulse"
        pulses.append(((p, i), (q, j)))
    assert enrol.keys() == tickets.keys() and all(p != e for p, _ in enrol)
    assert all(t == sorted(t) for t in marks.values())
    assert len(marks[c]) == 313
    for h, motor in ((c, dc), (e, de)):
        assert all(
            by_payer[motor, q] == len(marks[h]) for q in chart[str(motor)]["doors"]
        )
    assert len(row["shots"]) == len(pulses) == (0 if name == "silent" else 21)
    active = parked = 0

    def verify_bids(bids, occupied):
        assert [len(bid) - 1 for bid in bids] == [2, 2 - occupied]
        assert all(not dial for bid in bids for dial in bid[:-1])
        assert SOURCE["M"]["flight"](c, bids[1][-1], chart) == [c, e]

    verify_bids(row["original_bids"], 0)
    assert [sw[0] for sw in row["switches"]] == (
        [2] if name == "parked" else [2, 107, 212]
    )
    for mark, dc_stock, ds, (at_c, at_e), prior, after in row["switches"]:
        assert marks[c][mark - 1] == (c, at_c)
        verify_bids(prior, active)
        active += dc_stock
        parked += ds
        assert active in (0, 1) and active + parked == 1
        verify_bids(after, active)
    verify_bids(row["final_bids"], active)

    if name == "silent":
        assert set(enrol.values()) == {"clock"} and len(marks[e]) == 312
        return None
    stamps = []
    for n, ((issue, receipt), shot) in enumerate(
        zip(pulses, row["shots"], strict=True)
    ):
        trigger = 3 + 15 * n
        resident = (
            (name == "vacant-middle") != (7 <= n < 14) if name != "parked" else False
        )
        assert marks[c][trigger - 1] == (c, shot["trigger"])
        assert shot["resident"] == resident
        verify_bids(shot["bids"], resident)
        stamps.append(tuple(bisect_left(marks[h], (h, v)) for h, v in (issue, receipt)))
        assert stamps[-1][0] == trigger
    counts = [
        tuple(t - s for t, s in zip(late, early, strict=True))
        for early, late in zip(stamps, stamps[1:])
    ]
    assert all(k == 15 for k, _ in counts)
    bins, low, high = COUNT["solve"](order, marks[e], pulses[0][0], pulses[-1][0])
    delayed = name == "pause-E"
    expected = [15] * 20
    if delayed:
        expected[6] = 9
    assert [v for _, v in counts] == expected
    last_e_mark = 297 if delayed else 303
    assert stamps[0] == (3, 3) and stamps[-1] == (303, last_e_mark)
    assert bins == ((0, 3), (0, last_e_mark)) and (low, high) == (0, last_e_mark)
    print(
        name,
        "motor counts",
        len(marks[c]),
        len(marks[e]),
        "first and last issues/receipts",
        stamps[0],
        stamps[-1],
        "transition spacings",
        counts[6],
        counts[13],
        "E marks between C issues",
        (low, high),
        "remote issue bins",
        bins,
    )
    if name == "pause-E":
        assert len(marks[e]) == 306 and row["refills"] == [[pulses[7][1][1], 306, 642]]
        # E hears the eighth pulse after the exhausted motor’s 102nd delivery.
        assert marks[e][101] < pulses[7][1] < marks[e][102]
        assert stamps[7] == (108, 102)
    else:
        assert not row["refills"] and len(marks[e]) == 312
    return counts


def main():
    records = SOURCE["M"]["load"](HERE / "books.json.gz")
    assert records["14"]["trials"] == records["18"]["trials"]
    for width, panel in records.items():
        rows = panel["trials"]["blank"]["continuation"]
        assert set(rows) == {
            "filled-middle",
            "vacant-middle",
            "parked",
            "pause-E",
            "silent",
        }
        for label in ("vacant-middle", "parked"):
            assert all(
                rows[label][key] == rows["filled-middle"][key]
                for key in ("prior", "words", "retired", "science")
            )
        for name, trial in rows.items():
            read(trial, panel["roster"], name)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
