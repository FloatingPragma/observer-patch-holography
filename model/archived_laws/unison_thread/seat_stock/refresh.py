"""Fixed local decoders and calibration checks for the fresh continuations."""

from collections import Counter
import json

from . import eight as e, refresh_run as r


def at294(words5, partners6):
    """One observer, no stop indicator. Zero denotes an inside seat."""
    if words5[0] == 50:
        return 0
    e.check(words5[0] == 52, "not a receipt")
    if words5[1] == 68:
        return 221 if partners6[1] == 213 else 213
    e.check(words5[1] == 70 and words5[2] in (68, 70), "changed row")
    return 294 if words5[2] == 70 else 300


def at295(words, partners6):
    if words[4, 0] == 70:
        return 0
    e.check(words[4, 0] == 68, "transfer")
    if partners6[1] != 294:
        return 294
    if len(words) < 12:
        return -1
    if tuple(words[11]) == (40, 52, 80):
        return 300
    if len(words) < 36:
        return -1
    return 213 if tuple(words[35]) == (30, 40, 40) else 221


def report(view=r.VIEW):
    rows = []
    checks = Counter()
    near = []
    for index, p in e.packets(view, r):
        w, lab = p["word"], p["lab"]
        u = at294(w[4, 294], lab[5, 294])
        v = at295(w[:, 295], lab[5, 295])
        blank = at294(w[4, 294], (295, 213, 300))
        adversary = at294(w[4, 294], (213, 295, 300))
        i, _, _ = e.labels(p)
        true = 0 if i < 4 else e.SITES[i]
        e.check(
            u == true and (v == 0) == (true == 0) and (v == 294) == (true == 294),
            "forecast",
        )
        for h, j in ((294, 213), (295, 294)):
            if (h == 294 and true not in (213, 221)) or (h == 295 and not true):
                continue
            ballot = (295, 213, 300) if h == 294 else (293, 294, 292)
            delta = int(true == j)
            diff = float(p["close"][e.r.EDGES[2 if h == 294 else 0]]) - 0.5
            if delta:
                near.append(abs(diff))
                e.check(diff != 0, "tie")
            expected = sorted(ballot, key=lambda g: -diff * delta * int(g == j))
            e.check(lab[5, h].tolist() == expected, "appointment")
        checks["writes"] += len(w)
        checks["outside"] += int(true != 0)
        checks["294_correct"] += int(u == true)
        checks["295_correct"] += int(v == true)
        checks["295_missing"] += int(v < 0)
        checks["294_no_order_errors"] += int(blank != true)
        checks["294_changed_order_errors"] += int(adversary != true)
        rows.append([index, true, u, v, len(w)])
    e.check(set(v[1] for v in rows) == {0, *e.OUTER}, "coverage")
    return dict(
        count=len(rows),
        scores=dict(checks),
        minimum_gap=min(near),
        by_seat={
            str(j): dict(Counter(str(v) for _, i, _, v, _ in rows if j == i))
            for j in (0, *e.OUTER)
        },
        columns=["index", "target", "294", "295", "writes"],
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
