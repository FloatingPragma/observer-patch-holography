"""Compare possible dependence, observation and delivery on the same intervals."""

from collections import defaultdict
import json

import numpy as np

from .. import front, packet
from ..crossing import run as crossing
from . import branch, survey


def support(info, lab):
    """Rows are receiving homes. Every matrix acts on sets of earlier closes."""
    eye = np.eye(20, dtype=bool)
    n = eye.copy()
    n[np.arange(20)[:, None], np.array(info["neighbors"])] = True
    r = np.array(
        [[bool(set(x) & set(y)) for y in info["faces"]] for x in info["faces"]]
    )
    out = defaultdict(list)
    for row in lab[1:4]:
        m = eye.copy()
        for i, j in front._contacts(row):
            m[i] = m[j] = m[i] | m[j]
        for name, step in dict(
            imports=n,
            slots=m,
            neighbors=m @ n,
            loops=(m @ n) | r,
            early_corner=m @ r,
            late_corner=r @ m,
        ).items():
            out[name].append(step)
    return out


def interval(steps, site=16):
    future = [np.arange(20) == site]
    for step in steps:
        future.append(step @ future[-1])
    past = [np.arange(20) == site]
    for step in steps[::-1]:
        past.append(step.T @ past[-1])
    return {
        (t, int(k))
        for t, (a, b) in enumerate(zip(future, reversed(past)), 1)
        for k in np.flatnonzero(a & b)
    }


def report():
    # Group the 480 archived trials by setting and measured gate.
    groups = defaultdict(set)
    signs = defaultdict(set)
    counts = defaultdict(int)
    by_answer = defaultdict(dict)
    seen = set()
    for row, _, key, i, t, h in crossing.load():
        counts[row] += 1
        group = row + ("+" if h[1, 11] > 0 else "-")
        z = int(h[2, 12])
        signs[group].add(z)
        if key in seen:
            continue
        seen.add(key)
        groups[group].add(survey.history((i, t, h), 16, 11))
        for rule, steps in support(i, t["lab"]).items():
            result = interval(steps)
            if result != by_answer[rule].setdefault(z, result):
                raise ValueError("different intervals within a sign")
    intervals = {}
    for rule, sets in by_answer.items():
        plus, minus = sets[1], sets[-1]
        intervals[rule] = dict(
            plus=len(plus),
            minus=len(minus),
            extra_minus=sorted(minus - plus),
            extra_plus=sorted(plus - minus),
        )
    # The new arms have different paths. Count separately including early stops.
    data = branch.load()
    new = {}
    for k, (i, t, h) in data.items():
        summary = {r: len(interval(steps)) for r, steps in support(i, t["lab"]).items()}
        if summary != new.setdefault(k[:3] + k[-1], summary):
            raise ValueError("a setting change at fixed sign alters the count")
    return dict(
        source=packet.digest(crossing.BOOK),
        counts=dict(counts),
        groups={
            g: dict(distinct=len(rows), answers=sorted(signs[g]))
            for g, rows in groups.items()
        },
        intervals=intervals,
        branches=new,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
