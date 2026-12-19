"""Four inequalities around each ordered pair of returns. No clock fits."""

from itertools import pairwise
import json

import numpy as np

from .collect import HOMES, VIEW, archive, read

FIRST_LATE = 22


def chain(table, path, offset):
    """Compose label bounds, discarding each chain at its first missing event."""
    t = table.shape[2]
    labels = np.arange(1, t + 1)
    rows = [labels]
    for a, b in pairwise(path):
        f = table[a, b, labels.clip(1, t) - 1]
        step = f + offset
        labels = np.where((labels > 0) & (f <= t) & (step >= 1) & (step <= t), step, 0)
        rows.append(labels)
    return np.stack(rows, axis=1)


def contrast(table, anchor, extra, double):
    """First signed count has order B,C on the strict lower side, second C,B."""
    a, b, c = anchor, (anchor + 1) % 3, (anchor + 2) % 3
    paths = [(a, b, a), (a, c, a)]
    if double:
        paths = [(*paths[i], *paths[1 - i][1:]) for i in (0, 1)]
    lower = [chain(table, path, -1 - extra) for path in paths]
    upper = [chain(table, path, extra) for path in paths]
    complete = np.logical_and.reduce([x[:, -1] > 0 for x in lower + upper])
    count = [int(complete.sum())]
    late = [int(complete[FIRST_LATE - 1 :].sum())]
    witnesses = []
    for i in (0, 1):
        lo, hi = lower[i], upper[1 - i]
        gap = lo[:, -1] - hi[:, -1]
        fail = complete & (gap >= 0)
        count.append(int(fail.sum()))
        late.append(int(fail[FIRST_LATE - 1 :].sum()))
        if fail.any():
            pick = int(np.argmax(np.where(fail, gap, -1)))
            witnesses.append([lo[pick].tolist(), hi[pick].tolist()])
        else:
            witnesses.append(None)
    return dict(count=count, late=late, witnesses=witnesses)


def assess(table):
    t = table.shape[2]
    return dict(
        writes=t,
        missing=(table > t).sum(2).tolist(),
        anchors={
            str(h): [
                dict(
                    extra=k,
                    commute=contrast(table, a, k, True),
                    rank=contrast(table, a, k, False),
                )
                for k in range(3)
            ]
            for a, h in enumerate(HOMES)
        },
    )


def control(change=False):
    """Artificial rounded bins. Times are exact integers on a shared scale."""
    i = np.arange(1, 161)
    clocks = np.array([10 * i + i * i // 80, 11 * i + 3, 9 * i + i * i // 65])
    delays = np.array([[0, 38, 103], [42, 0, 84], [81, 70, 0]])
    f = np.empty((3, 3, len(i)), dtype=int)
    for a, b in np.ndindex(3, 3):
        times = clocks[a] + delays[a, b]
        if change and (a, b) == (0, 1):
            times = times + clocks[0] // 2
        f[a, b] = 1 + np.searchsorted(clocks[b], times)
    return f


def report():
    controls = {}
    for change in (False, True):
        data = assess(control(change))
        controls["changing" if change else "fixed"] = {
            name: [r[name]["count"] for r in data["anchors"]["0"]]
            for name in ("commute", "rank")
        }
    return dict(
        pin=archive.digest(VIEW / "hashes.json"),
        homes=list(HOMES),
        late=FIRST_LATE,
        controls=controls,
        starts={key: assess(table) for key, table in read()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
