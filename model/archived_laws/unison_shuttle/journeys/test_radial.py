"""Check the stationary bounds and home 0 visits from the compressed parent tables."""

from collections import defaultdict, deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest

from . import radial

HERE = Path(__file__).parent
SEEDS = ("717002", "818010", "919006", "1020040", "1130007")
N = 1280


def test_receipts():
    source = (HERE / "survey.json").read_bytes()
    survey = json.loads(source)
    assert survey["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    assert set(survey["histories"]) == set(SEEDS)
    saved = json.loads((HERE / "radial.json").read_bytes())
    assert saved["survey"] == sha256(source).hexdigest()
    assert saved == radial.run()


def follow(successor, q):
    """Start from every occupied reference close. Stop on loss or first return."""
    trips = []
    for t in np.flatnonzero(q[:, 0]).tolist():
        path = [0]
        while (home := successor.get((t + len(path), path[-1]))) is not None:
            path.append(home)
            if home == 0:
                if len(path) > 2:
                    trips.append(dict(start=t + 1, sign=int(q[t, 0]), homes=path))
                break
    return trips


def check_trips(trips, row):
    visits = defaultdict(list)
    by_sign = defaultdict(list)
    overlap = []
    for i, trip in enumerate(trips):
        a = trip["start"]
        b = a + len(trip["homes"]) - 1
        for j in range(i):
            prev = trips[j]
            if prev["start"] + len(prev["homes"]) - 1 > a:
                overlap.append([j, i])
        observed = defaultdict(list)
        for clock, home in enumerate(trip["homes"][1:-1], start=a + 1):
            observed[home].append(clock)
        for h, labels in observed.items():
            first, last = min(labels), max(labels)
            assert row["outbound"][h] <= first - a
            assert row["inbound"][h] <= b - last
            entry = [i, a, b, first, last]
            visits[str(h)].append(entry)
            by_sign[h, trip["sign"]].append(entry)
    assert row["destinations"] == len(visits)
    assert row["entries"] == visits
    assert row["overlaps"] == sorted(overlap)
    for key, groups in (("by_target", visits), ("by_sign", by_sign)):
        counts = [0] * 4
        for visits_here in groups.values():
            for left, right in zip(visits_here, visits_here[1:]):
                change = (right[2] - right[1]) - (left[2] - left[1])
                if left[2] > right[1]:
                    counts[3] += 1
                else:
                    counts[0 if change > 0 else 1 if change < 0 else 2] += 1
        assert row[key] == dict(
            repeated=sum(len(v) > 1 for v in groups.values()), consecutive=counts
        )


def bfs(adj, origin=0):
    todo = deque([origin])
    distance = [N] * N
    distance[origin] = 0
    while todo:
        i = todo.popleft()
        for j in adj[i]:
            if distance[j] == N:
                distance[j] = distance[i] + 1
                todo.append(j)
    return distance


def check_graph(edges, row):
    out, back, either, force = ([set() for _ in range(N)] for _ in range(4))
    for i, j in edges:
        out[i].add(j)
        back[j].add(i)
        either[i].add(j)
        either[j].add(i)
    g, h, d = map(bfs, (out, back, either))
    assert row["outbound"] == g and row["inbound"] == h and row["undirected"] == d
    finite = {i for i in range(1, N) if g[i] < N and h[i] < N}
    assert row["finite"] == len(finite)
    assert row["aligned"] == sum(x < N for x in d[1:])
    assert row["directed_edges"] == len(edges)
    radius = [
        g[i] + h[i] for i in range(N)
    ]  # twice radius, including finite sentinel extension
    shift = [h[i] - g[i] for i in range(N)]
    assert row["max_twice"] == max(radius[i] for i in finite)
    tight, zeros = 0, []
    for i, j in edges:
        assert g[j] <= g[i] + 1 and h[i] <= h[j] + 1 and abs(d[i] - d[j]) <= 1
        step = 2 + shift[j] - shift[i]
        diff = abs(radius[i] - radius[j])
        assert diff <= step
        if i in finite and j in finite:
            assert (diff == step) == (g[i] + 1 == g[j] or h[j] + 1 == h[i])
            if diff == step:
                # Euclidean cosine numerator at the saturated maximum.
                assert (
                    radius[i] ** 2 + radius[j] ** 2 - step**2
                    == 2 * radius[i] * radius[j]
                    > 0
                )
                tight += 1
                force[i].add(j)
                force[j].add(i)
                if step == 0:
                    zeros.append([i, j])
    assert row["tight"] == tight
    assert row["coincident"] == len(zeros) > 0 and row["collision"] == min(zeros)
    component = bfs(force, min(finite))
    assert {i for i, x in enumerate(component) if x < N} == finite
    assert row["forced_groups"] == [len(finite)]


@pytest.mark.parametrize("seed", SEEDS)
def test_archived_histories(seed):
    ref = json.loads((HERE / "survey.json").read_bytes())["histories"][seed]
    row = json.loads((HERE / "radial.json").read_bytes())["histories"][seed]
    with np.load(HERE / f"{seed}.npz", allow_pickle=False) as data:
        parent, q = data["parent"], data["charge"]
    assert q.shape == parent.shape == (ref["closes"], N)
    assert parent.dtype == np.dtype("<i2") and q.dtype == np.int8
    assert sha256(parent.tobytes()).hexdigest() == ref["parent"]
    assert sha256(q.tobytes()).hexdigest() == ref["charge"]
    assert np.all(parent[0] == -1) and parent.min() >= -1 and parent.max() < N
    assert not q[-1].any() and q.min() >= -1 and q.max() <= 1
    t, child = np.nonzero(parent != -1)
    origin = parent[t, child]
    assert np.all(q[t, child] != 0) and np.array_equal(q[t, child], q[t - 1, origin])
    # Key the one-step successor by the departure close's one-based label.
    successor = dict(zip(zip(t.tolist(), origin.tolist()), child.tolist()))
    assert len(successor) == len(t) == ref["steps"]
    trips = follow(successor, q)
    assert trips == ref["excursions"]
    check_trips(trips, row)
    moves = [(i, j) for (_, i), j in successor.items() if i != j]
    assert len(moves) == ref["moves"]
    check_graph(set(moves), row)
    if seed == "1020040":
        assert [row[k][572] for k in ("outbound", "inbound", "undirected")] == [7, 7, 7]
        assert row["entries"]["572"] == [[20, 3155, 3419, 3366, 3366]]
        # Pooled legs with destination labels, not one time-ordered journey.
        for path, labels in (
            (
                [0, 129, 139, 216, 218, 220, 537, 572],
                [3480, 1480, 68, 204, 569, 1545, 3366],
            ),
            (
                [572, 542, 210, 217, 164, 197, 195, 0],
                [350, 3333, 1047, 302, 1275, 590, 212],
            ),
        ):
            assert len(labels) == len(path) - 1 == 7
            assert all(
                parent[k - 1, j] == i
                for i, j, k in zip(path[:-1], path[1:], labels, strict=True)
            )


def test_repeated_visit_and_mixed_sign_control():
    trips = [
        dict(start=2, sign=-1, homes=[0, 1, 2, 2, 2, 1, 0]),
        dict(start=4, sign=1, homes=[0, 1, 0]),
        dict(start=8, sign=-1, homes=[0, 1, 0]),
    ]
    rep = radial.repeats(trips)
    assert rep["entries"]["1"] == [[0, 2, 8, 3, 7], [1, 4, 6, 5, 5], [2, 8, 10, 9, 9]]
    assert rep["overlaps"] == [[0, 1]]
    assert rep["by_target"] == dict(repeated=1, consecutive=[0, 0, 1, 1])
    assert rep["by_sign"] == dict(repeated=1, consecutive=[0, 1, 0, 0])
