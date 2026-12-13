"""Two common home receipts that obstruct a stationary flat order in any dimension."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from .ranges import IDS, digest, packed_blocks, require

PANEL = Path(__file__).with_name("ranges.json")
RECORD = PANEL.with_name("ranges_limit.json")
TARGETS = (1444937728, 1451623809)


def extract(folder, reference):
    header = folder / "histories.json"
    require(digest(header) == reference["histories_sha256"], "seven histories")
    records = {r["receiver"]: r for r in json.loads(header.read_bytes())["records"]}
    hits = []
    for owner in IDS:
        rec = records[owner]
        path = folder / f"{owner}.npz"
        require(digest(path) == rec["journal_sha256"], "journal digest")
        found = {}
        for k, t, c in packed_blocks(path, rec["origins"]):
            for x in TARGETS:
                if int(k[0]) <= x <= int(k[-1]):
                    j = k.searchsorted(np.uint64(x))
                    require(k[j] == x, "missing receipt")
                    found[x] = (int(t[j]), int(c[j] // 4), int(c[j] % 4))
            if int(k[-1]) >= TARGETS[-1]:
                break
        hits.append(found)
    rows = []
    for x in TARGETS:
        times, slots, loads = zip(*(h[x] for h in hits), strict=True)
        require(len(set(loads)) == 1, "home load differs")
        rows.append(
            dict(origin=x, load=loads[0], arrivals=list(times), ingress=list(slots))
        )
    return dict(panel_sha256=digest(PANEL), receipts=rows)


def check(record, ref):
    require(record["panel_sha256"] == digest(PANEL), "panel changed")
    require(tuple(ref["offsets"]) == IDS, "receiver order")
    first, second = record["receipts"]
    require(first == ref["thirds"][1]["witnesses"]["lower"], "first witness replay")
    require((first["origin"], second["origin"]) == TARGETS, "origin identity")
    x, y = first["arrivals"], second["arrivals"]
    require(x[3] == x[0] - 1 and y[1] == y[0] - 1 and y[3] == y[0] + 1, "timing split")
    d = ref["direct_records"]
    h = ref["productive_ticks"]
    gap = d[0][4]
    require(
        all(d[i][0] == 1 and d[i][4] == gap - 1 for i in (1, 3)), "two receiver arms"
    )
    require(
        0 <= x[3] - (gap - 1) and x[3] + gap - 1 <= h[4] and y[1] + gap - 1 <= h[4],
        "projection records",
    )
    bounds = []
    for row in [x, y]:
        require(
            all(0 < t <= stop for t, stop in zip(row, h, strict=True)), "pulse coverage"
        )
        a, b = row[0], row[4]
        require(gap < b and b + gap <= h[0], "B bracket")
        r = F(a - 1, 2)
        excess = gap + 1 - (b - a)
        require(0 < excess < gap - 1, "opposing directions")
        bounds.append(2 * excess * (F(1, gap - 1) + 1 / r))
    u, v = bounds
    require(u < F(62, 1000) ** 2, "first direction")
    require(
        v / 2 < F(113, 1000) and v * (1 - v / 4) < F(46, 100) ** 2, "second direction"
    )
    require(1 / (2 * (r - 1)) < F(1, 1000), "finite distance")
    last = min(h[3], h[0] - 1)
    require(
        1 <= y[0] < x[3] <= last and F(2 * (x[3] - y[0]), last - 1) < F(41, 100),
        "clock drift",
    )
    # The remaining expression is affine in each norm between zero and one.
    worst = max(
        41 * (1 - q) * 10 + 62 * q + 460 * (p + q) + 113 * (1 - p) + 1
        for p in [0, 1]
        for q in [0, 1]
    )
    require(worst == 983 and worst < 1000, "contradiction margin")
    return dict(maximum_in_thousandths=worst, required_strictly_above=1000)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--folder",
        type=Path,
        help="seven certified NPZ histories for independent extraction",
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    ref = json.loads(PANEL.read_bytes())
    if args.write and not args.folder:
        parser.error("--write requires --folder")
    data = extract(args.folder, ref) if args.folder else json.loads(RECORD.read_bytes())
    result = check(data, ref)
    if args.write:
        RECORD.write_text(json.dumps(data, indent=2) + "\n")
    require(data == json.loads(RECORD.read_bytes()), "changed readings")
    print(json.dumps(result))
