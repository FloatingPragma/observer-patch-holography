"""Local volume tests on occupied radar rectangles and nested cuts."""

import json
import re
import numpy as np

from . import collect


def versions(t, shell):
    # One eligible event for each home at hop distance (f-p)/2.
    table = np.zeros((t, t), dtype="<i4")
    for d, n in enumerate(shell):
        if 2 * d < t:
            i = np.arange(t - 2 * d)
            table[i, i + 2 * d] = n
    return table


def diamonds(table):
    return table[::-1].cumsum(0).cumsum(1)[::-1]


def rectangle(count, t, r, h, d):
    # [lo,hi) by (a,b] in one-based active labels.
    lo, hi = t - r - h + 1, t - r + 1
    a, b = t + r + d - 1, t + r + d + h - 1
    return (
        count[lo - 1, b - 1]
        - count[hi - 1, b - 1]
        - count[lo - 1, a - 1]
        + count[hi - 1, a - 1]
    )


def flat_units(r, h, d):
    """Twelve times the flat rectangle volume divided by pi."""
    # Place the four diamond tips exactly at their stated labels.
    lag = 2 * r + d + h - 2
    return h * h * (6 * lag * lag + h * h)


def largest(a, b):
    # Verify the maximizing ratio by integer cross multiplication.
    index = np.unravel_index(np.argmax(a / b), a.shape)
    if (b <= 0).any() or (a * b[index] > a[index] * b).any():
        raise ValueError("uncertified maximum")
    return index


def shape(x, t):
    if not len(t):
        return None
    left, middle, right = x[:, :-2], x[:, 1:-1], x[:, 2:]
    violation = 2 * middle - left - right
    i, j = largest(violation, 2 * middle + left + right)
    first = 16 * x[:, 3]
    second = x[:, 7]
    (k,) = largest(abs(first - second), first + second)
    return dict(
        n=len(t),
        violations=int((violation > 0).sum()),
        convex=[int(t[i]), int(j + 2), *x[i, j : j + 3].tolist()],
        flat=[int(t[k]), int(x[k, 3]), int(x[k, 7])],
        at8=[int(x[:, 7].min()), int(x[:, 7].max())],
    )


def measure(table, ref):
    size = len(table)
    count = diamonds(table)
    # Complete common windows for the 16-radius test.
    t = np.arange(22, size - 16 + 1)
    r = np.arange(1, 17)[None, :]
    x = count[t[:, None] - r - 1, t[:, None] + r - 1]
    groups = dict(all=shape(x, t))
    for g in ("low", "high"):
        labels = np.isin(t, ref[g]["labels"])
        groups[g] = shape(x[labels], t[labels])
    cells = []
    for h in (1, 2, 4):
        for radius in (2, 4, 8):
            for d in (0, 1):
                t = np.arange(22, size - radius - d - h + 2)
                m = rectangle(count, t, radius, h, d)
                if (m < 0).any():
                    raise ValueError("negative mixed difference")
                i, j = m.argmin(), m.argmax()
                cells.append(
                    [
                        h,
                        radius,
                        d,
                        len(t),
                        int((m == 0).sum()),
                        int(t[i]),
                        int(m[i]),
                        int(t[j]),
                        int(m[j]),
                        flat_units(radius, h, d),
                    ]
                )
    return dict(bounded=int(table.sum()), shape=groups, cells=cells)


def report():
    data = {}
    for key, table, shell, ref, one in collect.inputs():
        data[key] = dict(
            writes=ref["last"] + 1,
            anchors={
                str(h): dict(
                    contact=measure(table[i], ref),
                    version=measure(versions(len(table[i]), shell[i]), ref),
                    support=one[i].tolist(),
                )
                for i, h in enumerate(collect.HOMES)
            },
        )
    return dict(pin=collect.archive.digest(collect.VIEW / "hashes.json"), starts=data)


if __name__ == "__main__":
    lines = json.dumps(report(), indent=1)
    print(re.sub(r"\[[,\s\d-]+\]", lambda m: "".join(m[0].split()), lines))
