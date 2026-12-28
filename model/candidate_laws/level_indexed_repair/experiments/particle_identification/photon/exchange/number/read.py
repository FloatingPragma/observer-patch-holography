"""Score all enrolled windows using terminal words; verify common-rail controls."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DECODE = runpy.run_path(str(HERE.parent / "read.py"))["decode"]
DETECTORS = (1301, 1311)
CLOSE = (1394, 1308)
DRAIN = 653


def load(path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def reports(dev, opening, src, data, pair):
    cases = data["cases"]
    r = {int(k): v for k, v in data["doors"].items()}
    u = {"A": 1679, "B": 1689}[src]
    counts = []
    for n in range(3):
        row = cases[f"{dev}/{opening}/{src}/{n}"]
        a, v, c = (row[k] for k in ("before", "science", "closed"))
        assert all(v[s].startswith(t) for s, t in a.items()) and all(
            c[s].startswith(t) for s, t in v.items()
        )
        prep, absorbed, _ = DECODE(a, r, DRAIN)
        assert not absorbed
        assert sum(len(z) for z in prep.values()) == 2 * (n + 2) if n else not prep
        if n:
            issued = [p[1] for p in prep[u] if not p[0]]
            side = r[u].index(1676)
            auxiliary = [r[u][(side + i) % 3] for i in (1, 2)]
            assert issued == ([1676] if n == 2 else []) + auxiliary + [1676]
            assert [p[1] for p in prep[1676]] == [u] * n and all(
                p[0] for p in prep[1676]
            )
            assert all(row[2] == 0 for local in prep.values() for row in local)
        loc, sink, _ = DECODE(v, r, DRAIN)
        assert len(sink) == n
        finished, all_sink, _ = DECODE(c, r, DRAIN)
        assert all_sink == sink
        ends = tuple(sum(item["gate"] == d for item in sink) for d in DETECTORS)
        for d, mark in zip(DETECTORS, CLOSE):
            earlier = loc.get(d, [])
            new = finished[d][len(earlier) :]
            assert len(new) == 1 and new[0][0] and new[0][1] == mark
            # Observers need only their two own locally paid drain-side counts
            # up to the positive registered closing receipts.
            assert ends[DETECTORS.index(d)] == sum(
                not p[0] and p[1] // 2 == DRAIN for p in earlier
            )
        assert (
            ends
            == [
                (0, 0),
                ({42: (1, 0), 2: (0, 1), 15: (1, 0), 0: (0, 1)}[opening]),
                pair,
            ][n]
        )
        counts.append(ends)
    return counts


def verify():
    data = load(HERE / "books.json.gz")
    assert len(data["cases"]) == 48
    openings = (42, 2, 15, 0)
    for dev in ("primary", "held"):
        for src in ("A", "B"):
            by_dose = [[], [], []]
            for w in openings:
                pair = (1, 1)
                if src == "A" and w == 42:
                    pair = (2, 0)
                if src == "B" and w == 2 and dev == "primary":
                    pair = (0, 2)
                for n, out in enumerate(reports(dev, w, src, data, pair)):
                    by_dose[n].append(out)
            for n in range(3):
                assert Counter(sum(row) for row in by_dose[n]) == {n: 4}
            assert Counter(by_dose[1]) == {(0, 1): 2, (1, 0): 2}
            split = Q(by_dose[2].count((1, 1)), 4)
            assert split == (1 if dev == "held" and src == "B" else Q(3, 4))
            print(
                f"{dev} {src}: all singles counted, pair split {split}, "
                f"minimum non-common-split fraction {2 * split - 1}"
            )
    print(
        "48 closed zero/one/two trials verified, including double occupancy on each physical side."
    )


if __name__ == "__main__":
    verify()
