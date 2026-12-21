"""Check each two-home result by a forward witness at the declared source split."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path
import sys
from ...unison_tally.meters import require
from .release import BOOK
from ..corner.release import settings
from ...unison_return_field.replay import label


def root(v):
    scale = 1 << 80
    n = isqrt((v.numerator * scale * scale) // v.denominator)
    return F(n, scale), F(n + 1, scale)


def bounds(value):
    return F(2 * value - 1, 2000000), F(2 * value + 1, 2000000)


def witness(readings, m2):
    # Unit reserve and a declared m² enter this independent forward check only.
    # Solve W=h²/(1+E) for the larger magnitude and W=h²/(1-E)
    # for the smaller. Both maps increase. Round each range inward.
    (_, a, c), (_, b, d) = readings
    y, p = sorted((abs(a), abs(b)))
    left, right = max(bounds(c)[0], bounds(d)[0]), min(bounds(c)[1], bounds(d)[1])
    for h, sign in ((p, 1), (y, -1)):
        lo, hi = bounds(h)
        lower = root(lo * lo + m2)[0 if sign == 1 else 1]
        upper = root(hi * hi + m2)[1 if sign == 1 else 0]
        if 1 + sign * upper <= 0 or 1 + sign * lower <= 0:
            return False
        left = max(left, lo * lo / (1 + sign * lower))
        right = min(right, hi * hi / (1 + sign * upper))
    return max(0, left) < right


def booking(item):
    """Keep the unresolved turns and check the counts before pooling settings."""
    data = item["scale"]
    c = Counter(data["counts"])
    events = data["events"]
    require(len(events) == c["resolved"], "scale reports")
    require(len({tuple(e["source"]) for e in events}) == len(events), "duplicate turn")
    failures = (
        "work_conflict",
        "work_sign",
        "small_work",
        "ambiguous",
        "inconsistent",
        "weak",
        "wide",
    )
    lost = sum(c[k] for k in failures)
    require(c["sources"] == c["resolved"] + c["no_pair"] + lost, "source count")
    require(
        c["resolved"] == c["clock"] + c["clock_miss"] + c["no_clock"],
        "clock count",
    )
    forward = item["primary"]
    f = Counter(forward["counts"])
    require(f["issued"] == len(forward["events"]), "forward count")
    return dict(
        turns=f["turn"],
        quiet=f["quiet"],
        forecasts=f["issued"],
        discriminating=f["distinct"],
        transverse=f["distinct_h"],
        axial=f["distinct_axial"],
        sources=c["sources"],
        no_pair=c["no_pair"],
        failed=lost,
        resolved=c["resolved"],
        clock=c["clock"],
        later=c["later"],
    )


def audit(data):
    cases = dict(data["cases"])
    totals = defaultdict(Counter)
    stamps = {}
    examples = {}
    bookings = {}
    for level, seed in BOOK:
        for law in ("cross", "axial"):
            for name in ("spindle", "loom"):
                m2 = F(3, 16) if name == "spindle" else F(1, 4)
                location = f"{law}-{seed}/{name}"
                for spec in settings(level, seed):
                    k = location + "/" + label(spec)
                    item = cases.pop(k)
                    require(
                        stamps.setdefault(location, item["manifest"])
                        == item["manifest"],
                        "hand manifest",
                    )
                    group = law + "/" + name + "/" + spec["arm"]
                    total = totals[group]
                    res = item["scale"]
                    c = res["counts"]
                    bookings[k] = booking(item)
                    total.update(c)
                    total.update(
                        {"pairs_" + key: n for key, n in res["every_pair"].items()}
                    )
                    total.update(item["primary"]["counts"])
                    total.update(
                        {"external_" + key: n for key, n in item["transfer"].items()}
                    )
                    for event in res["events"]:
                        ids = [
                            event["source"][0],
                            *(r[0][0] for r in event["readings"]),
                        ]
                        require(
                            len(set(ids)) == 3 and min(event["steps"]) >= 2,
                            "remote readings",
                        )
                        valid = witness(event["readings"], m2)
                        total["witness" if valid else "no_witness"] += 1
                        l, h = event["scale"]["m"]
                        require(l > 0 and l <= h, "weight interval")
                        if F(l) ** 2 <= m2 <= F(h) ** 2:
                            total["split"] += 1
                        alternate = F(7, 16) - m2
                        if F(l) ** 2 > alternate or F(h) ** 2 < alternate:
                            total["other_excluded"] += 1
                        if valid and event["clock"] and level == 2:
                            examples.setdefault(group, dict(run=k, **event))
    require(not cases, "unexpected booking")
    return dict(
        training=data["training"],
        transfer_manifest=data["transfer_manifest"],
        manifests=stamps,
        bookings=bookings,
        groups=dict(totals),
        examples=examples,
    )


if __name__ == "__main__":
    result = audit(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")))
    for k, v in result["groups"].items():
        print(
            k,
            {
                s: v.get(s, 0)
                for s in ["resolved", "witness", "split", "other_excluded"]
            },
        )
    Path(sys.argv[2]).write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
