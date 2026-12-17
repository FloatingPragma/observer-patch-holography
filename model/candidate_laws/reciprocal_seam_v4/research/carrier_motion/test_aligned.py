"""Controls independent of the axial filter, and both receiver reconstructions."""

from collections import deque
from itertools import combinations, pairwise

import numpy as np

from . import aligned, depth, registration
from .test_motion import same, saved


def test_projected_steps():
    n = registration.eigenframe()
    np.testing.assert_allclose((n[8] + n[10]) @ n[[0, 1, 2, 3]].T, 0, atol=1e-13)
    d = (n[[3, 1, 10]] - n[[0, 2, 8]]) / 2
    np.testing.assert_allclose(d @ d.T, aligned.FRAME @ aligned.FRAME.T, atol=1e-13)
    assert np.linalg.matrix_rank(d, tol=1e-12) == 2
    # An actual mixed contact of the other registration restores rank.
    assert np.linalg.matrix_rank(np.vstack([d, (n[3] - n[10]) / 2]), tol=1e-12) == 3
    a, b = aligned.A, aligned.B
    squared = (aligned.FRAME**2).sum(axis=1)
    slope = a * a / (a + b)
    np.testing.assert_allclose(
        squared, slope * (aligned.FRAME[:, 0] + b) + b * b, atol=1e-14
    )
    assert (1 - b) / 2 > 0.0746


def test_journal_and_strict_writes():
    source, data = aligned.read()
    archive = saved("slice")
    assert source["origins"] == 13113716 and source["contacts"] == 17320260
    assert sum(source["pairs_by_home_type"].values()) == source["contacts"]
    assert all(
        row["unordered_pairs"] <= row["capacity"] for row in source["matched_boxes"]
    )
    # Independent comparison of the early archive rows to the masked patch.
    ix = {int(k): i for i, k in enumerate(data["names"])}
    for label, h, _, m, n, contacts in archive["origins"]:
        i = ix[label]
        assert data["versions"][i] == h and tuple(data["ab"][i]) == (m, n)
        visit = [
            [int(p), int(data["names"][j])]
            for p, j in zip(data["ports"][i], data["adjacent"][i], strict=True)
            if j >= 0 and data["versions"][j] <= archive["through_version"]
        ]
        assert contacts == visit
    # Count matches using only the two receiver reports at the end.
    i, _, _, q, _, _, m, n = data["reports"].T
    assert (i.size, 2) == data["writes"].shape

    def pairs(keys):
        sizes = np.unique(keys, return_counts=True)[1]
        return int(sizes @ (sizes - 1)) // 2

    assert pairs(i) == source["strict"]["starts"]
    assert pairs(m + n) == source["strict"]["aligned_at_end"]
    assert np.array_equal(m + n, 2 * i + (q != 8))
    assert set(source["strict"]["witnesses"]) == {s + t for s in "uvw" for t in "uvw"}


def test_graph_without_an_axial_test():
    # No row, order, orientation or destination coordinate enters the
    # expansion. Start from the measured launch and compare only the
    # lengths of the two enrolled steps, rejecting shared destinations.
    source, data = aligned.read()
    n = registration.eigenframe()
    names, ports, adj = data["names"], data["ports"], data["adjacent"]
    outgoing = [
        {int(j): int(p) for j, p in zip(row, ps, strict=True) if j >= 0}
        for row, ps in zip(adj, ports, strict=True)
    ]
    choices = []
    for i, row in enumerate(outgoing):
        choices.append(
            [
                (j, np.linalg.norm(n[p] - n[outgoing[j][i]]) > 1.85)
                for j, p in row.items()
            ]
        )
    size = source["patch"]["count"]
    result = saved("aligned")[-1]

    def code(i, j):
        return min(i, j) * size + max(i, j)

    start = code(*map(int, np.searchsorted(names, result["origin"])))
    reached = {start: 0}
    todo = deque([start])
    edges = 0
    while todo:
        current = todo.popleft()
        i, j = divmod(current, size)
        for x, s in choices[i]:
            for y, t in choices[j]:
                if s != t or x == y or x == j or y == i:
                    continue
                edges += 1
                key = code(x, y)
                if key not in reached:
                    reached[key] = reached[current] + 1
                    todo.append(key)
    assert len(reached) == result["reachable"]
    assert edges == 2 * result["comparisons"]
    for arm in result["arms"]:
        end = code(*map(int, np.searchsorted(names, arm["holders"][-1])))
        assert reached[end] == arm["writes"]
    # Only after closing the search compare the two reports at every stop.
    lo, hi = divmod(np.fromiter(reached, dtype=np.int64), size)
    assert np.array_equal(data["versions"][lo] % 2, data["versions"][hi] % 2)
    assert np.array_equal(data["ab"][lo].sum(axis=1), data["ab"][hi].sum(axis=1))


def test_both_instruments_and_arms():
    saved_graph = saved("aligned")
    same(aligned.run(), saved_graph)
    recorded = depth.run()
    same(recorded, saved("depth"))
    first, rest = saved("matched")["trials"][:6], recorded["trials"]
    assert len(first) == 6 and len(rest) == 7
    for arm, rec, field in zip(saved_graph[-1]["arms"], first, rest[:6], strict=True):
        assert arm["writes"] == field["writes"] == len(rec["electric"])
        assert list(map(sorted, arm["holders"])) == rec["presence"]
        for (src, dst), reports in zip(
            pairwise(arm["holders"]), rec["electric"], strict=True
        ):
            assert len(set(src + dst)) == 4
            assert sorted(
                (s, t) if d < 0 else (t, s) for s, t, d, _ in reports
            ) == sorted(zip(src, dst, strict=True))
        np.testing.assert_allclose(field["shift"], arm["displacement"], atol=1e-10)
        np.testing.assert_allclose(
            np.array(field["shift"]) / field["writes"], arm["per_write"], atol=1e-10
        )
    assert rest[-1]["peak_axial_variance"] > 0.4736


def test_joint_ranges_without_positions():
    source, data = aligned.read()
    a = depth.integrate(data, source["receiver_offset"], aligned.tables()[0])
    ids = saved("matched")["trials"][:6]
    labels = [ids[0]["presence"][0]] + [t["presence"][-1] for t in ids]
    spots = a[np.searchsorted(data["names"], labels)]
    # Use only the smaller sum of individual squared distances. The
    # origin and the six stops force three independent directions.
    cost = np.zeros((7, 7))
    for i, j in combinations(range(len(spots)), 2):
        cost[i, j] = cost[j, i] = (
            min(np.sum((spots[i] - order) ** 2) for order in (spots[j], spots[j][::-1]))
            / 2
        )
    gram = (cost[0, 1:, None] + cost[0, None, 1:] - cost[1:, 1:]) / 2
    assert np.linalg.matrix_rank(gram, tol=1e-8) == 3
    np.testing.assert_allclose(
        gram[1::2, 1::2], np.diag((8 * aligned.AXES) ** 2), atol=1e-9
    )
    assert np.linalg.det(gram[1::2, 1::2]) > 1.6e7
    np.testing.assert_allclose(
        spots[0].mean(axis=0), spots[-1].mean(axis=0), atol=1e-10
    )
    assert cost[0, -1] > 185


def test_radii_and_sky():
    _, data = aligned.read()
    board = aligned.patch(data)
    pairs, g = aligned.pair_graph(board, 32)
    start = aligned.index(board, pairs, 0, 0, 16)
    seen, _ = aligned.breadth_first_order(g, start)
    _, p, t, h, _ = board
    left, right = pairs[seen].T
    k, e = p[left].astype(int), h[left].astype(int)
    y, z = (t[left] + t[right]) // 2, (t[right] - t[left]) // 2 - 32
    q = k * k - 2 * k * e
    d = k * k + e * e + y * y + z * z
    assert (d % 2 == e * e).all() and (q >= -e * e).all()
    assert len(np.unique(np.stack([d, q], axis=1), axis=0)) == 76221
    assert not ((q == 3 * (q + 2 * e * e)) & (d == 3 * (q - e * e)) & (d > 0)).any()
    targets = [
        (8, 0, 16),
        (-8, 0, 16),
        (0, 13, 16),
        (0, -13, 16),
        (0, 0, 3),
        (0, 0, 29),
    ]
    ids = [aligned.index(board, pairs, *target) for target in targets]
    assert np.isin(ids, seen).all()
    x = aligned.point(board, pairs[[start, *ids]])
    displ = x[1:] - x[0]
    radii = np.linalg.norm(displ, axis=1)
    assert 1.0043 < radii.max() / radii.min() < 1.0044
    sky = displ / radii[:, None]
    np.testing.assert_allclose(sky.mean(axis=0), 0, atol=1e-13)
    np.testing.assert_allclose(sky.T @ sky / 6, np.eye(3) / 3, atol=1e-13)
