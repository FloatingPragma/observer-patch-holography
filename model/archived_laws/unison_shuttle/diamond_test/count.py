"""Compare two readers of the same sealed Shuttle history."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..transit import order, surveys

HERE = Path(__file__).parent
PIN = "d30b4c6d358bd87cd6df896b75ad78e8cae77994a677c033920d5d2284e808e5"
HOMES = [0, 654, 572, 1204, 1019]
GAPS = (2, 4, 6, 7)
RULES = ("rings", "contacts", "versions")
BUDGETS = (0, 10, 20)


def compatible(x, y, z, d, p=0, q=100):
    """Necessary AM-GM bound with relative tolerance p/q."""
    if not (0 <= p < q and min(x, y, z) > 0 and d > 0):
        raise ValueError("positive counts and dimension, tolerance in [0,1)")
    return ((q + p) * z) ** 2 >= 4**d * (q - p) ** 2 * x * y


def summarize(rows):
    return {
        rule: {
            str(d): [
                sum(not compatible(*row["counts"], d, p) for row in rows[rule])
                for p in BUDGETS
            ]
            for d in (4, 3)
        }
        for rule in RULES
    }


def compare(cones):
    rows = []
    for k in GAPS:
        a, b, c = 100 - k, 100, 100 + k
        spans = []
        for lo, hi in ((a, b), (b, c), (a, c)):
            size = hi - lo - 1
            # Match the same interior labels in both directions.
            inner = cones(lo, 1)[:size] & cones(hi, -1)[:size][::-1]
            spans.append(inner)
        for j, i in enumerate(HOMES):
            layers = [((s >> j) & 1).sum(axis=1) for s in spans]
            rows.append(
                dict(
                    home=i,
                    k=k,
                    counts=[int(v.sum()) for v in layers],
                    peak=max(int(v.max()) for v in layers),
                )
            )
    return rows


def primary(info, tape):
    data = order.panels(info, tape)
    rows = {}
    for rule in RULES:
        traces = {
            t: order.trace(data, HOMES, rule, t, 13)
            for t in (100, *(100 + s * k for s in (-1, 1) for k in GAPS))
        }
        rows[rule] = compare(lambda t, direction: traces[t][int(direction > 0)])
    return rows


def second(info, tape):
    # Check counts using sequentially matched contacts and Python integers.
    from ..transit.test_transit_order import meetings
    from ..transit.audit_timing import near

    visits = meetings(info, tape["lab"])
    stars = near(info["faces"]).tolist()

    def cone(rule, t, step):
        old = [0] * len(stars)
        for j, i in enumerate(HOMES):
            old[i] = 1 << j
        out = []
        for _ in range(13):
            new = old.copy()
            if rule != "versions":
                for i, j, _ in visits[t - int(step < 0)][::step]:
                    new[i] = new[j] = new[i] | new[j]
            if rule != "contacts":
                for i, row in enumerate(
                    stars if rule == "rings" else info["neighbors"]
                ):
                    for j in row:
                        new[i] |= old[j]
            t += step
            out.append(new)
            old = new
        return np.array(out)

    rows = {}
    for rule in RULES:
        check = []
        for k in GAPS:
            a, b, c = 100 - k, 100, 100 + k
            stats = []
            for lo, hi in ((a, b), (b, c), (a, c)):
                f = cone(rule, lo, 1)
                r = cone(rule, hi, -1)
                stats.append(
                    [
                        np.bincount(f[t - lo - 1] & r[hi - t - 1], minlength=32)
                        for t in range(lo + 1, hi)
                    ]
                )
            for j, home in enumerate(HOMES):
                layer = [
                    np.asarray(s)[:, np.arange(32) & (1 << j) != 0].sum(axis=1)
                    for s in stats
                ]
                check.append(
                    dict(
                        home=home,
                        k=k,
                        counts=[int(x.sum()) for x in layer],
                        peak=max(int(x.max()) for x in layer),
                    )
                )
        rows[rule] = check
    return rows


def main(root):
    out = []
    for receiver, read in ((0, primary), (1279, second)):
        info, tape, digest = surveys.open_survey(root, receiver)
        if digest != PIN or info["passes"] != 514 or len(info["faces"]) != 1280:
            raise ValueError("wrong history")
        out.append(read(info, tape))
        del info, tape
    if out[0] != out[1]:
        raise ValueError("different counts")
    report = dict(
        manifest=PIN,
        plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        receivers=[0, 1279],
        budgets_percent=BUDGETS,
        violations=summarize(out[0]),
        rows=out[0],
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
