"""Check complementary strict groups on the recorded five-target tables."""

import itertools
import json
import numpy as np

from . import read

SPLITS = list(itertools.combinations(range(5), 1)) + read.PAIRS


def splits(rows, homes):
    found = []
    for subset in SPLITS:
        outside = [i for i in range(5) if i not in subset]
        for direction in ("near", "far"):
            y = rows if direction == "near" else -rows
            margin = y[:, outside].min(axis=1) - y[:, subset].max(axis=1)
            k = int(margin.argmax())
            if margin[k] > 0:
                found.append(
                    dict(
                        subset=list(subset),
                        which=direction,
                        source=int(homes[k]),
                        readings=rows[k].tolist(),
                        gap=int(margin[k]),
                    )
                )
    return found


def report():
    info, tape, _, _ = read.run.receive(read.KEY, 0, read.ROOT)
    centers, groups = read.selection(info)
    pair, orders = read.order.links(info, tape["lab"])
    out, back = read.sweep(pair, orders, centers)
    T = info["passes"]
    cases = []
    for tag in ("reply", "one_later"):
        table = read.replies(out, back, int(tag == "one_later"))
        for corner, group in enumerate(groups):
            targets = centers[group]
            homes = np.setdiff1d(np.arange(len(info["faces"])), targets)
            rows = table[1:, homes][:, :, group]
            valid = (rows <= T).all(axis=2)
            scores, _ = read.scores(np.where(valid[:, :, None], rows, 0))
            for i in np.flatnonzero(scores.min(axis=1) > 0):
                values = rows[i, valid[i]]
                sources = homes[valid[i]]
                witnesses = splits(values, sources)
                cases.append(
                    dict(
                        table=tag,
                        label=int(i + 1),
                        corner=corner,
                        centers=targets.tolist(),
                        rows=len(sources),
                        count=len(witnesses),
                        excluded=len(witnesses) == 30,
                        witnesses=witnesses,
                    )
                )
    return dict(
        plan=read.run.booking.digest(read.HERE / "FLAT_PLAN.md"),
        base=read.run.booking.digest(read.HERE / "results.json"),
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
