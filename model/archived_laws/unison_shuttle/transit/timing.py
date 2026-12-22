"""Compare complete and incomplete routes carrying the same list of fixed delays."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from . import order, surveys
from .ranges import STATIONS, HERE
from ..cycles import paths
from ..current.read import layers

END = 500
STARTS = 400


def arrivals(info, tape, end=END):
    """Propagate latest reached origin labels. Invert the monotone column."""
    mesh, left, right, *_ = paths.arrangements(info, tape["lab"])
    if len(left) < end:
        raise ValueError("short delivery")
    groups = order.rings(info["faces"])
    n = len(STATIONS)
    last = np.zeros((mesh.n, n), np.int16)
    channels = np.empty((end, n, n), np.int16)
    for t in range(end):
        if t:
            old = last.copy()
            for block in layers(mesh, left[t], right[t]):
                a, b = mesh.pair[block].T
                last[a] = last[b] = np.maximum(last[a], last[b])
            for g in groups:
                joined = np.max(old[g], axis=1)
                np.maximum.at(last, g, joined[:, None, :])
        last[list(STATIONS), np.arange(n)] = t + 1
        channels[t] = last[list(STATIONS)].T
    assert np.all(np.diff(channels, axis=0) >= 0)
    answer = np.empty_like(channels, dtype="<i2")
    for i in range(n):
        for j in range(n):
            answer[:, i, j] = 1 + np.searchsorted(
                channels[:, i, j], np.arange(1, end + 1)
            )
    return answer


def route(table, path, debit):
    labels = [np.arange(1, STARTS + 1)]
    for i, j in zip(path[:-1], path[1:], strict=True):
        last = labels[-1]
        threshold = table[np.minimum(last, END) - 1, i, j]
        values = np.where(
            (last <= END) & (threshold <= END), threshold - debit, END + 1
        )
        if min(values) < 1:
            raise ValueError("earlier close outside assay")
        labels.append(values)
    return np.array(labels).T


def compare(table, directed, slack):
    home_starts = np.zeros((len(STATIONS), STARTS), bool)
    total, failures = 0, 0
    witness = None
    for i, j, k in permutations(range(len(STATIONS)), 3):
        path = [i, j, i, k, i] if directed else [i, j, k, i]
        hit = route(table, path, 0)
        miss = route(table, path[::-1], slack + 1)
        usable = (hit[:, -1] <= END) & (miss[:, -1] <= END)
        bad = usable & (hit[:, -1] <= miss[:, -1])
        total += int(usable.sum())
        failures += int(bad.sum())
        home_starts[i] |= bad
        if bad.any() and witness is None:
            ix = np.flatnonzero(bad)[0]
            witness = dict(
                hits=[
                    [STATIONS[v], int(t)] for v, t in zip(path, hit[ix], strict=True)
                ],
                misses=[
                    [STATIONS[v], int(t)]
                    for v, t in zip(path[::-1], miss[ix], strict=True)
                ],
            )
    return dict(
        directed=directed,
        slack=slack,
        total=total,
        violations=failures,
        starts=int(home_starts.sum()),
        home_zero=int(home_starts[0].sum()),
        witness=witness,
    )


def run(*roots):
    out = dict(
        plan=sha256((HERE / "CLOCK_PLAN.md").read_bytes()).hexdigest(),
        stations=list(STATIONS),
        histories={},
    )
    for root, (key, pin) in zip(roots, surveys.ARCHIVES, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        assert sha256((pin / "manifest.json").read_bytes()).hexdigest() == digest
        table = arrivals(info, tape)
        out["histories"][key.split("-")[1].split("/")[0]] = dict(
            manifest=digest,
            table=sha256(table.tobytes()).hexdigest(),
            trials=[compare(table, d, s) for d in (True, False) for s in (0, 1)],
        )
        del info, tape
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
