"""Compare recorded sign lineages and opening flux with the five-station charts."""

from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from ...chime import sphere
from ..cycles import paths
from ..current.read import layers
from . import surveys, timing, waiting
from .ranges import HERE, STATIONS

Z = NormalDist().inv_cdf(1 - 0.01 / 24)


def complete_tracks(info, tape, end):
    mesh, left, right, u, v, x = paths.arrangements(info, tape["lab"])
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(np.int16)
    q = words[:, 0, 0] // 27 - 1
    live = np.where(q, np.arange(mesh.n), -1)
    counter = mesh.n
    visits = []
    for t in range(end):
        for group in layers(mesh, left[t], right[t]):
            active = group[(u[t, group] != 1) | (v[t, group] != 1)]
            if not len(active):
                continue
            i, j = mesh.pair[active].T
            a, b, c = u[t, active] - 1, v[t, active] - 1, x[t, active] - 1
            if (q[i] != a).any() or (q[j] != b).any():
                raise ValueError("mismatched opening")
            both = a * b
            # Collisions terminate both labels even when the signs coincide.
            cancelled = both < 0
            live[i[cancelled]] = live[j[cancelled]] = -1
            twins = mesh.pair[active[both > 0]].ravel()
            live[twins] = np.arange(counter, counter + len(twins))
            counter += len(twins)
            moved = (both == 0) & (a != c)
            src, dst = i[moved], j[moved]
            live[src], live[dst] = live[dst], live[src]
            q[src], q[dst] = q[dst], q[src]
            q[i[cancelled]] = q[j[cancelled]] = 0
            if (q[i] != c).any() or (q[j] != a + b - c).any():
                raise ValueError("mismatched close")
        if np.any((live >= 0) != (q != 0)) or np.any(q != words[:, t, 2] // 3 % 3 - 1):
            raise ValueError("inconsistent charge labels")
        visits.append(live.copy())
    closes = words[:, :end, 2].T // 3 % 3 - 1
    return np.array(visits), closes, mesh.pair


def tracks(info, tape, end):
    tags, closes, pair = complete_tracks(info, tape, end)
    return tags[:, STATIONS], closes[:, STATIONS], pair


def links(tags, q):
    # Identify the immediately preceding station observation, even on a dwell.
    seen, trips = {}, []
    parent = np.full((*q.shape, 2), -1, dtype="<i2")
    for t, i in zip(*np.nonzero(q), strict=True):
        key = tags[t, i]
        if key in seen:
            s, j = seen[key]
            assert q[t, i] == q[s, j] and t > s
            parent[t, i] = (s, j)
            if i != j:
                trips.append([int(s + 1), int(j), int(t + 1), int(i), int(q[t, i])])
        seen[key] = t, i
    return trips, sha256(parent.tobytes()).hexdigest()


def field(q, pair, tape):
    # Divergence at a home. The next opening reads the previous close.
    incidence = (pair[:, 0, None] == STATIONS).astype(int) - (
        pair[:, 1, None] == STATIONS
    )
    if not np.array_equal(incidence.T @ incidence, 3 * np.eye(5)):
        raise ValueError("shared meter or missing side")
    y = (tape["lo"][1 : len(q)] + tape["hi"][1 : len(q)]) / 2
    g = y @ incidence
    w = q[:-1] - q[:-1].mean(axis=0)
    b = float(np.sum(w**2))
    if not b:
        raise ValueError("no occupation change")
    c = float(np.sum(w * g))
    se = 3 / np.sqrt(b)
    low = max(0.0, abs(c) - Z * se * b)
    out = dict(
        contrast=c,
        weight=b,
        gain=c / b,
        se=float(se),
        conditional_focus=float(2 * low**2 / (9 * b)),
    )
    columns = np.stack([(q[:-1] > 0).astype(int), -(q[:-1] < 0).astype(int)], axis=2)
    design = (columns - columns.mean(axis=0)).reshape(-1, 2)
    if np.linalg.matrix_rank(design) == 2:
        coeff = np.linalg.lstsq(design, g.ravel(), rcond=None)[0]
        errors = 3 * np.sqrt(np.diag(np.linalg.inv(design.T @ design)))
        out.update(signed=coeff.tolist(), errors=errors.tolist())
    return out


def passages(q, tags, table, chart):
    end = len(table)
    spans, digest = links(tags, q)
    static, growing = [
        waiting.predictions(chart, r, np.arange(1, end + 1))[0] for r in (0, -1)
    ]
    trips = []
    for n, i, m, j, sign in spans:
        k = n - 1, i, j
        assert table[k] <= m
        trips.append(
            [
                STATIONS[i],
                n,
                STATIONS[j],
                m,
                sign,
                int(table[k]),
                int(static[k]),
                int(growing[k]),
            ]
        )
    early = []
    for t, i, j in zip(*np.nonzero((table < growing) & (table <= end)), strict=True):
        if t < waiting.TRAIN:
            raise ValueError("unexpected early training threshold")
        f = int(table[t, i, j])
        common = tags[t, i] >= 0 and tags[t, i] == tags[f - 1, j]
        early.append(
            [
                STATIONS[i],
                int(t + 1),
                STATIONS[j],
                f,
                int(q[t, i]),
                int(q[f - 1, j]),
                bool(common),
            ]
        )
    return dict(
        parent=digest,
        passages=trips,
        early=early,
        plus=(q > 0).sum(0).tolist(),
        minus=(q < 0).sum(0).tolist(),
    )


def run(*roots):
    data = json.loads((HERE / "waiting.json").read_bytes())
    out = dict(
        plan=sha256((HERE / "CARRIERS_PLAN.md").read_bytes()).hexdigest(),
        homes=list(STATIONS),
        z=Z,
        histories={},
    )
    for root, (key, row) in zip(roots, data["histories"].items(), strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        assert digest == row["manifest"]
        end = waiting.TOTAL if "later" in row else waiting.TRAIN
        table = timing.arrivals(info, tape, end=end)
        assert row["table"] == sha256(table.tobytes()).hexdigest()
        tags, q, pair = tracks(info, tape, end)
        result = passages(q, tags, table, row["fit"]["models"][2])
        if "later" in row:
            assert len(result["early"]) == row["later"]["3_growing"]["early"]
        out["histories"][key] = dict(
            manifest=digest, end=end, **result, electric=field(q, pair, tape)
        )
        del info, tape
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
