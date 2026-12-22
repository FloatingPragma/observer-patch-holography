"""Retrospective clock sensitivity on the unchanged 1663001 delivery."""

from collections import Counter, defaultdict
import json
from math import cos, pi, prod, sqrt
from pathlib import Path
import sys

from . import lineage as link
from .tetra_run import SETTINGS

B = SETTINGS[328][1:]
WINDOW = range(18, 189)


def bound(lengths):
    # Two detectors differ only in the free phase at B over this window.
    # Use the ideal analytic Spindle generator, including its scalar shift.
    delta = (pi / 6) * ((3 + sqrt(5)) / 2) / (2 * 171)
    affinity = prod(cos(k * delta) if k * delta < pi / 2 else 0.0 for k in lengths)
    tv = sqrt(max(0.0, 1 - affinity * affinity))
    return dict(
        counts=dict(sorted(Counter(lengths).items())),
        turns=sum(lengths),
        reads=len(lengths),
        sum_squares=sum(k * k for k in lengths),
        affinity_min=affinity,
        tv_max=tv,
        best_success_max=(1 + tv) / 2,
    )


def analyze(root=None):
    info, data = link.packet.load()
    receipts = link.receipts(info, data, root)
    words, signs = data["words"], data["sign"]
    mates = link.certify.mates(data["labels"], words, signs)
    last = len(words) + 1
    by_read = defaultdict(list)
    for h in B:
        for t in WINDOW:
            # The free rotation precedes all three contacts on this write.
            p = link.trace(t - 1, h, words, mates, signs)
            end = p["release"] or (last, p["final"], 0)
            by_read[end].append((t, h))
    rows = []
    for (t, h, value), group in sorted(by_read.items()):
        rows.append(
            dict(
                active=t != last,
                write=t if t != last else None,
                home=h,
                sign=value or None,
                turns=sorted(group),
            )
        )
    active = [r for r in rows if r["active"]]
    return dict(
        delivery=receipts,
        seam=328,
        homes=B,
        first=WINDOW.start,
        last=WINDOW.stop - 1,
        at_station=bound([len(r["turns"]) for r in active if r["home"] in B]),
        shared=bound([len(r["turns"]) for r in active]),
        with_private=bound([len(r["turns"]) for r in rows]),
        endpoints=rows,
    )


if __name__ == "__main__":
    print(
        json.dumps(analyze(Path(sys.argv[1]) if len(sys.argv) > 1 else None), indent=1)
    )
