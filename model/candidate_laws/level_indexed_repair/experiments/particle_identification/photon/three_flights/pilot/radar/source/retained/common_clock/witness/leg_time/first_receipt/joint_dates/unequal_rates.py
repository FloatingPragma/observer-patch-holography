"""Construct exact dates on both single-call histories using two transferable, unequal pilot rates."""

from fractions import Fraction as Q
from math import ceil
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

A, B = 417, 160
SCALE = 10**7
GAIN = Q(1, 100)
KEY = "3/1/12/16/160/one"


def check(guide, archive):
    model = run_path(str(guide))
    calls = json.loads(gzip.decompress(archive.read_bytes()))
    blank = model["SOURCE"]["load"](guide.parents[1] / "labels.json.gz")
    total = 0
    for name, _, _, _, legs in model["archive"]():
        if name not in calls:
            continue
        trial = calls[name][KEY]
        keep = {}
        for station, tape in trial["raw"].items():
            extra = set(trial["added"].get(station, []))
            data = bytes.fromhex(tape)
            keep[int(station)] = [i for i in range(len(data)) if i not in extra]
            projected = bytes(data[i] for i in keep[int(station)]).hex()
            assert projected == blank[name]["3"].get(station, "")
        assert {str(u) for u, ids in keep.items() if ids} == set(blank[name]["3"])
        assert sum(map(len, trial["added"].values())) == 6

        books, matched = model["RELAY"]["L"]["signed"](trial["raw"], False)
        words = {
            u: [v if sign == "out" else -v for sign, v, _ in book]
            for u, book in books.items()
        }
        seq, pred = model["CLOCK"]["order"](words)
        floors = {}
        for issue, receive, (_, hi) in legs:
            u, i = issue
            v, j = receive
            edge = ((u, keep[u][i]), (v, keep[v][j]))
            assert matched[edge[1]] == edge[0] and edge[0] in pred[edge[1]]
            floors[edge] = ceil(GAIN * hi * SCALE)
            if (u, v) == (A, B):
                bond = floors[edge]
        # The paid B→A return uses the forward bond's purchased work length.
        # The common lower conversion for the two directions is a hypothesis.
        (report_in,) = [i for i in trial["added"][str(A)] if words[A][i] == -B]
        report_out = matched[A, report_in]
        assert report_out[0] == B and report_out[1] in trial["added"][str(B)]
        floors[report_out, (A, report_in)] = bond
        assert len(floors) == len(legs) + 1

        fixed = {}
        for u, payer in ((A, 422), (B, 1601)):
            ticks = [i for i, v in enumerate(words[u]) if v == -payer]
            assert len(ticks) == 36
            for n, i in enumerate(ticks, 1):
                date = n * SCALE if u == A else (101 * n - 13) * (SCALE // 100)
                fixed[u, i] = date
        # Construct an integer date for every signed event. One lattice step on
        # every ordinary order edge gives strictness; priced edges have their
        # own outward-rounded transit floors. The arbitrary start is only a
        # lower bound for events before either calibrated receipt clock begins.
        date = {}
        for e in seq:
            earliest = max(
                (date[p] + max(1, floors.get((p, e), 0)) for p in pred[e]),
                default=-100 * SCALE,
            )
            if e in fixed:
                assert earliest <= fixed[e], (name, e, Q(earliest - fixed[e], SCALE))
                date[e] = fixed[e]
            else:
                date[e] = earliest
        assert all(
            date[e] - date[p] >= max(1, floors.get((p, e), 0))
            for e in seq
            for p in pred[e]
        )
        assert all(date[b] - date[a] >= span for (a, b), span in floors.items())
        assert all(date[e] == t for e, t in fixed.items())
        print(
            name,
            len(seq),
            "strictly dated entries;",
            len(floors),
            "priced legs including B→A",
        )
        total += 1
    assert total == 2


if __name__ == "__main__":
    assert __debug__
    guide = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) > 1
        else Path(__file__).resolve().parent / "guide.py"
    )
    archive = (
        Path(sys.argv[2])
        if len(sys.argv) > 2
        else Path(__file__).with_name("mark_reports.json.gz")
    )
    check(guide, archive)
