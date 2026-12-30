"""Decode C's one-bit report at E and predict the subsequent held fork readings."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
load = R["load"]


def verify(box, before, source):
    chart, circuit = box["roster"], box["ring"]
    c, relay = circuit[:2]
    for mode, group in box["trials"].items():
        e = group["emitter"]
        dc = group["clocks"][1]
        for name, row in group["books"].items():
            original = before["trials"][mode]["books"][name]
            assert all(
                row[k] == original[k]
                for k in ("words", "prior", "opening_bids", "handling")
            )
            observation = bytes.fromhex(row["words"][str(c)])
            ops = [word % 8 for word in observation]
            left = ops.index(chart[str(c)]["doors"].index(relay))
            right = ops.index(3 + chart[str(c)]["incoming"].index(relay), left + 1)
            local = ops[left + 1 : right].count(3 + chart[str(c)]["incoming"].index(dc))
            report = row["report"]
            # This fresh fragment contains exactly one payment from C to each door.
            events, tickets, _ = R["OPT"]["books"](
                {h: "" for h in report}, report, chart
            )
            assert len(tickets) == 3 and all(u[0] == c for u in tickets)
            assert {v[0] for v in tickets.values()} == set(chart[str(c)]["doors"])
            word = bytes.fromhex(report[str(e)])
            assert len(word) == 1 and word[0] % 8 == 3 + chart[str(e)][
                "incoming"
            ].index(c)
            predicts_backtrack = bool(word[0] // 8 & 16)
            assert predicts_backtrack == (local >= 3)
            assert all(
                bool(events[v] // 8 & 16) == predicts_backtrack
                for v in tickets.values()
            )
            for h, book in row["probes"].items():
                route = R["PARENT"]["M"]["flight"](int(h), book, chart)
                comparison = R["PARENT"]["M"]["flight"](
                    int(h), original["probes"][h], chart
                )
                assert route == comparison
                vacant = source["trials"][mode]["sources"]["0"]["exposures"][
                    "source mark"
                ]["beams"][h]["words"]
                initial = R["PARENT"]["RAY"]["path"](int(h), vacant, chart)
                last = len(initial) - 1
                previous = initial[last - 2]
                assert previous != initial[last]
                assert route[:last] == initial[:last]
                assert route[last] == (
                    previous if predicts_backtrack else initial[last]
                )
    for mark in (2, 6):
        a = box["trials"]["ring"]["books"][f"{mark}/replace0"]
        b = box["trials"]["bypass"]["books"][f"{mark}/replace4"]
        assert all(a[k][str(e)] == b[k][str(e)] for k in ("prior", "words"))
        assert (
            bytes.fromhex(a["report"][str(e)])[0]
            ^ bytes.fromhex(b["report"][str(e)])[0]
            == 128
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    runs = load(HERE / "reports.json.gz")
    before = load(HERE / "held.json.gz")
    original = load(HERE.parent / "books.json.gz")
    assert runs["14"]["trials"] == runs["18"]["trials"]
    for w, box in runs.items():
        verify(box, before[w], original[w])
    print(
        "One signed bit changes E's prediction. All three subsequently measured exits agree at both widths."
    )
