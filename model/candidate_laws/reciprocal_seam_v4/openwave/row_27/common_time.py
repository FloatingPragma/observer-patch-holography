"""Compare dependency midpoints without consulting a dispatch timeline."""

from fractions import Fraction as F
from itertools import permutations
import json

from ..row_26.volume_glue import records


def compatible(offset):
    return all(
        offset[i][j] + offset[j][k] == offset[i][k]
        for i, j, k in permutations(range(len(offset)), 3)
    )


def overlap(d, h):
    result = []
    shifts = []
    for j, end in enumerate(h):
        # Latest i able to precede j(n), earliest i after j(n).
        # Allow equality on the station itself.
        first = max(d[i][j] for i in range(len(h)))
        last = min(end, *(t - d[j][i] for i, t in enumerate(h)))
        assert first <= last
        result.append([first, last])
        shifts.append([F(d[j][i] - d[i][j], 2) for i in range(len(h))])
    return result, shifts


def longest(d, h):
    """Unit-link order height from all permitted pasts, including local chains."""
    rank = [[] for _ in h]
    for n in range(max(h) + 1):
        for j, last in enumerate(h):
            if last < n:
                continue
            previous = []
            for i, end in enumerate(h):
                latest = min(end, n - (1 if i == j else d[i][j]))
                if latest >= 0:
                    previous.append(rank[i][latest])
            rank[j].append(1 + max(previous, default=-1))
    return rank


def read():
    src, panel, _ = records()
    d, h = panel["direct_records"], panel["productive_ticks"]
    intervals, shifts = overlap(d, h)
    assert compatible(shifts) and not any(any(row) for row in shifts)
    levels = longest(d, h)
    assert all(
        values == list(range(end + 1)) for values, end in zip(levels, h, strict=True)
    )
    a = max(v[0] for v in intervals)
    b = min(v[1] for v in intervals)
    assert a < b
    # Count all receiver events visible from at least one further clock.
    count = 0
    pairs = 0
    for j, t in enumerate(h):
        for k in range(t + 1):
            answers = []
            for i, u in enumerate(h):
                if i == j:
                    continue
                past = k - d[i][j]
                future = k + d[j][i]
                if past >= 0 and future <= u:
                    answers.append(past + future)
            assert all(twice == 2 * k for twice in answers)
            count += bool(answers)
            pairs += len(answers)
    return dict(
        manifest_sha256=src["manifest_sha256"],
        panel_sha256=src["panel_sha256"],
        receivers=src["receivers"],
        intervals=intervals,
        unit_link_levels=max(max(row) for row in levels) + 1,
        midpoint_offsets=[[int(v) for v in row] for row in shifts],
        thresholds=d,
        last_entry=h,
        common_inclusive=[a, b],
        full_crosscheck_events=sum(y - x + 1 for x, y in intervals),
        full_rectangle_events=len(h) * (b - a + 1),
        at_least_one_peer=count,
        peer_comparisons=pairs,
        total=sum(h) + len(h),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
