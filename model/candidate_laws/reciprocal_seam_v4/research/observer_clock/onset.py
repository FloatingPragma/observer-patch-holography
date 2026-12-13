"""Two overlapping visits with local release certificates. Retain the registered order."""

from collections import Counter
from itertools import combinations
import json

import numpy as np

from ...dynamics import Sector
from ...source import RUNS, MANIFEST, digest
from ..free_records.box import cli
from ..repair_geometry.handoff import contacts, replay, DIGESTS
from ..repair_geometry.boundary import opening


def scan(row, mounted):
    level = row["level"]
    path = RUNS / row["archive"]
    assert digest(path) == row["archive_sha256"]
    if mounted:
        m = MANIFEST.parent.parent / f"level{level}" / "manifest.json"
        assert digest(m) == DIGESTS[level - 1] and digest(
            m.parent / path.name
        ) == digest(path)
    with np.load(path, allow_pickle=False) as data:
        raw = data["primary_rows"]
        events, initial = contacts(raw, data["neighbors"], data["reverse"])
    history, final = replay(events, initial)
    assert final == raw[:, 1].tolist()
    local = [[] for _ in initial]
    for r, i, j, x, y in history:
        local[i].append((r, j, x, y))
        local[j].append((r, i, y, x))
    # An unexchanged single stays single during every later primary.
    # The ranks below are an offline replay of a valid local dispatch.
    since = [next((r for r, _, x, _ in ls if x == 1), float("inf")) for ls in local]
    cases = Counter()
    for b, links in enumerate(local):
        for (p, a, x, y), (q, c, u, v) in combinations(links, 2):
            assert p < q
            if 2 in (final[a], final[b], final[c]):
                cases["excluded_double"] += 1
                continue
            # Depend only on local service records. Compute one allowed dispatch
            # by exhausting eligible visits in the gaps between primary ranks.
            ready = max(since[a], since[b])
            finished = max(local[a][-1][0], links[-1][0])
            first = min(max(p, ready), finished)
            last = max(links[-1][0], local[c][-1][0])
            # The second exchange cannot assume a fresh single at B
            # after a possible arrival of a vacancy from A.
            second = max(first, min(max(q, ready, since[c]), last))
            assert first >= p and second >= max(first, q)
            if first < finished:
                assert since[a] <= first and since[b] <= first
            if second < last:
                assert ready <= first and since[c] <= second
            stale = u == v == 1 and max(first, q) < last and second >= last
            cases["refreshed"] += int(second < last and not (x == y == u == v == 1))
            cases["eligible"] += 1
            cases["first_before_second_primary"] += int(first < q)
            cases["both_before_local_finish"] += int(second < last)
            cases["later_guard_withheld"] += int(stale)
    if level == 3:
        # Verify every enrolled edge at the first three holders of our fresh control.
        path3 = [113, 115, 112, 88]
        for a in path3[:-1]:
            assert [(r, b) for r, b, *_ in local[a]] == [
                (p, b if a == c else c)
                for p, c, b in ((1, 113, 115), (2, 115, 112), (27, 112, 88))
                if a in (c, b)
            ]
    return dict(level=level, manifest=DIGESTS[level - 1], counts=dict(cases))


def read(mounted=False):
    source = json.loads((RUNS / "manifest.json").read_bytes())
    rows = [scan(t, mounted) for t in source["runs"] if t["level"] <= 4]
    # New copies. Hold all other visits at the exterior endpoint quiet with singles.
    s = Sector(((113, 115), (115, 112)), {113: 0, 115: 4, 112: 4}, (0, 0))
    before = opening(6, 4)
    after = sum(
        prob * opening(6, w[s.owners.index(112)])
        for w, prob in s.distribution(2).items()
    )
    assert before == 0 and abs(after - 0.25) < 1e-13
    # Even when all load records are safe, two competing orders do not agree.
    e = ((16, 12), (0, 16))
    order = []
    for edges, flux in ((e, (-1, -2)), (e[::-1], (-2, -1))):
        cell = Sector(edges, {0: 2, 16: 1, 12: 1}, flux)
        order.append(
            float(
                sum(
                    t
                    for w, t in cell.distribution(2).items()
                    if w[cell.owners.index(12)] == 2
                )
            )
        )
    np.testing.assert_allclose(order, [0, 0.25], atol=1e-13, rtol=0)
    return dict(
        release=source["release"],
        levels=rows,
        all=dict(sum((Counter(t["counts"]) for t in rows), Counter())),
        opening_at_112_88=[before, float(after)],
        at_12=order,
    )


if __name__ == "__main__":
    cli(read, __file__)
