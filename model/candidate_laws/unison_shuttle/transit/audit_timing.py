"""Check every fixed-delay comparison by reverse reach on receiver 1279's copy."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from . import surveys

HERE = Path(__file__).parent
HOMES = (0, 654, 572, 1204, 1019)
SEEDS = ("717002", "818010", "919006", "1020040")
LAST = 500


def near(faces):
    # One hop from the preceding close into every home sharing a corner.
    stars = {}
    for i, face in enumerate(faces):
        for u in face:
            stars.setdefault(u, set()).add(i)
    rows = [sorted(set.union(*(stars[u] for u in f))) for f in faces]
    longest = max(map(len, rows))
    return np.array([r + [i] * (longest - len(r)) for i, r in enumerate(rows)])


def reverse(readings, appointments, neighbours):
    # Work backwards. The ring branch stops at the original closes.
    ring = readings[neighbours].min(axis=1)
    cursor = [2] * len(readings)
    queue = list(range(len(readings)))
    count = 0
    while queue:
        i = queue.pop()
        if cursor[i] < 0:
            continue
        j = appointments[i][cursor[i]]
        if cursor[j] < 0 or appointments[j][cursor[j]] != i:
            continue
        together = np.minimum(readings[i], readings[j])
        readings[i] = readings[j] = together
        cursor[i] -= 1
        cursor[j] -= 1
        count += 1
        queue.extend((i, j))
    if count * 2 != len(cursor) * 3 or max(cursor) != -1:
        raise ValueError("incomplete reverse contact order")
    np.minimum(readings, ring, out=readings)


def earliest(info, tape):
    if "seed" in info or info["passes"] < LAST:
        raise ValueError("expected a complete L3 survey")
    neighbours = near(info["faces"])
    times = np.full((len(neighbours), len(HOMES)), LAST + 1, dtype="<i2")
    table = np.empty((LAST, len(HOMES), len(HOMES)), dtype="<i2")
    for n in range(LAST, 0, -1):
        times[HOMES, np.arange(len(HOMES))] = n
        table[n - 1] = times[list(HOMES)]
        if n > 1:
            reverse(times, tape["lab"][n - 1].tolist(), neighbours)
    assert (np.diff(table, axis=0) >= 0).all()
    assert np.all(
        np.diagonal(table, axis1=1, axis2=2) == np.arange(1, LAST + 1)[:, None]
    )
    assert np.all(table >= np.arange(1, LAST + 1)[:, None, None])
    return table


def recompute(table, trial):
    # Follow the two paths one starting label at a time. Never subtract
    # from 501. It indicates that the next threshold is unavailable.
    def walk(waypoints, start, penalty):
        path = [[waypoints[0], start]]
        for u, v in zip(waypoints[:-1], waypoints[1:], strict=True):
            m = first[u, v][path[-1][1] - 1]
            if m > LAST or m <= penalty:
                return None
            path.append([v, m - penalty])
        return path

    first = {
        (u, v): table[:, i, j].tolist()
        for i, u in enumerate(HOMES)
        for j, v in enumerate(HOMES)
        if i != j
    }
    count = bad = 0
    starts = set()
    example = None
    for i, j, k in permutations(HOMES, 3):
        if trial["directed"]:
            outbound, other = (i, j, i, k, i), (i, k, i, j, i)
        else:
            outbound, other = (i, j, k, i), (i, k, j, i)
        for n in range(1, 401):
            hits = walk(outbound, n, 0)
            misses = walk(other, n, 1 + trial["slack"])
            if hits is None or misses is None:
                continue
            count += 1
            if misses[-1][1] >= hits[-1][1]:
                bad += 1
                starts.add((i, n))
                if example is None:
                    example = dict(hits=hits, misses=misses)
    assert trial["total"] == count
    assert trial["violations"] == bad
    assert trial["starts"] == len(starts)
    assert trial["home_zero"] == sum(h == 0 for h, _ in starts)
    assert trial["witness"] == example


def run(*roots):
    report = json.loads((HERE / "timing.json").read_bytes())
    assert report["plan"] == sha256((HERE / "CLOCK_PLAN.md").read_bytes()).hexdigest()
    assert tuple(report["stations"]) == HOMES
    for seed, root in zip(SEEDS, roots, strict=True):
        item = report["histories"][seed]
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == item["manifest"]
        table = earliest(info, tape)
        del info, tape
        assert sha256(table.tobytes()).hexdigest() == item["table"]
        results = item["trials"]
        assert {(row["directed"], row["slack"]) for row in results} == {
            (True, 0),
            (True, 1),
            (False, 0),
            (False, 1),
        }
        for trial in results:
            recompute(table, trial)
        print(
            seed,
            "all 12,500 thresholds, counts and witnesses matched at 1279",
            flush=True,
        )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
