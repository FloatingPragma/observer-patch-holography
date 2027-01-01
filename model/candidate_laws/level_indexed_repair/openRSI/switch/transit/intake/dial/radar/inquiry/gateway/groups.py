"""Test one spacing for all local groups of up to three successive issues."""

from collections import Counter
from itertools import accumulate
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).resolve().with_name("service_times.py")))
INTERIOR = (2, 3, 5, 6)
STEP = 250


def groups(b):
    # Divide each interior run at every receipt and after three consecutive
    # issues. Only group beginnings receive independent dates.
    off = list(accumulate(map(len, b), initial=0))
    group = {}
    for u, book in enumerate(b):
        first = 0
        for i, x in enumerate(book):
            if x >= 3:
                continue
            if u not in INTERIOR or i == 0 or book[i - 1] >= 3 or i - first == 3:
                first = i
            group[off[u] + i] = off[u] + first, STEP * (i - first)
    return off, group


def prepare(b, paid, fixed, off, group):
    # A journal entry has date dates[k] + a + receipt*d. The layout,
    # including which dates are fixed, is common to the three tests.
    lines = []
    pins = {}
    for u, book in enumerate(b):
        line = []
        delivered = iter(paid[u])
        for i, x in enumerate(book):
            if x < 3:
                k, a = group[off[u] + i]
            else:
                r, v, s = next(delivered)
                assert r == i
                k, a = group[off[v] + s]
            receipt = x >= 3
            if u in fixed and fixed[u][i] is not None:
                pin = fixed[u][i] - a, int(u in (1, 4)) + receipt
                pins.setdefault(k, []).append(pin)
            line.append((k, a, receipt))
        lines.append(line)

    # Only free dates need lower bounds. Edges ending at a fixed date
    # are checked on the reconstructed books below. Process each free
    # date after all its free predecessors, regardless of delay.
    inputs = {}
    outputs = {}
    degree = {}
    internal = []
    for line in lines:
        for (i, a, r), (j, z, s) in zip(line, line[1:]):
            if i == j:
                internal.append((z - a, s - r))
            elif j not in pins:
                inputs.setdefault(j, []).append((i, a - z, r - s))
                if i not in pins:
                    outputs.setdefault(i, []).append(j)
                    degree[j] = degree.get(j, 0) + 1
    order = [i for i in inputs.keys() | outputs.keys() if i not in degree]
    for i in order:
        for j in outputs.get(i, ()):
            degree[j] -= 1
            if not degree[j]:
                order.append(j)
    assert not any(degree.values())
    return lines, pins, internal, [(i, inputs[i]) for i in order if i in inputs]


def fit(b, paid, fixed, off, group, d, margin=1, *, plan=None):
    if plan is None:
        plan = prepare(b, paid, fixed, off, group)
    lines, pins, internal, order = plan
    dates = [0] * off[-1]
    for k, entries in pins.items():
        base, shift = entries[0]
        dates[k] = base - shift * d
        for other, slope in entries[1:]:
            assert dates[k] == other - slope * d
    assert all(delta + slope * d > 0 for delta, slope in internal)
    for j, incoming in order:
        date = 0
        for i, delta, slope in incoming:
            lower = dates[i] + delta + slope * d + margin
            if lower > date:
                date = lower
        dates[j] = date
    t = [[dates[k] + a + r * d for k, a, r in line] for line in lines]
    for u, row in enumerate(t):
        assert all(x + margin <= y for x, y in zip(row, row[1:]))
        assert all(row[r] - t[v][s] == d for r, v, s in paid[u])
        if u in fixed:
            shift = d if u in (1, 4) else 0
            assert all(
                x is None or x == y + shift for x, y in zip(fixed[u], row, strict=True)
            )
        else:
            for i, op in enumerate(b[u]):
                if op < 3:
                    first = group[off[u] + i][0] - off[u]
                    assert row[i] - row[first] == (i - first) * STEP
    return t


def check():
    counts = Counter()
    for name, pr, b, first in S["menu"]():
        paid = S["D"]["routes"](pr, b)
        fixed = S["appointments"](b, paid, pr, first)
        off, key = groups(b)
        plan = prepare(b, paid, fixed, off, key)
        # The weak endpoints and one strict interior assignment suffice.
        for d, margin in ((0, 0), (250, 0), (100, 1)):
            fit(b, paid, fixed, off, key, d, margin, plan=plan)
        counts[name] += 1
        if counts[name] == 1:
            print(name, flush=True)
    assert counts == S["COUNTS"]
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
