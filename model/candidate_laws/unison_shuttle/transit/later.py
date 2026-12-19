"""Test later station arrivals with all 91 new locations and intervals frozen."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..current.read import layers
from ..cycles import paths
from . import order, surveys
from .ranges import HERE, STATIONS
from .rays import DATES
from .waiting import SCALE


def thresholds(root, homes, expected, labels, end):
    first, last = labels[0], labels[-1]
    info, tape, digest = surveys.open_survey(root, 0)
    if digest != expected or info["passes"] < end:
        raise ValueError("wrong survey")
    mesh, left, right, *_ = paths.arrangements(info, tape["lab"])
    rings = order.rings(info["faces"])
    earliest = np.full((mesh.n, 5), end + 1, dtype="<i2")
    out = np.empty((len(labels), len(homes), 5), dtype="<i2")
    for t in range(end, first - 1, -1):
        if t < end:
            old = earliest.copy()
            for block in layers(mesh, left[t], right[t])[::-1]:
                a, b = mesh.pair[block].T
                earliest[a] = earliest[b] = np.minimum(earliest[a], earliest[b])
            for g in rings:
                np.minimum.at(earliest, g, np.min(old[g], axis=1)[:, None, :])
        earliest[list(STATIONS), np.arange(5)] = t
        if t <= last:
            out[t - first] = earliest[homes]
    assert np.all(np.diff(out, axis=0) >= 0) and np.all(out > labels[:, None, None])
    return out


def forecasts(record, chart, homes):
    by_home = dict(zip(record["homes"], record["positions"], strict=True))
    points = np.array([by_home[h] for h in homes], dtype=np.int64)
    d2 = np.sum((points[:, None] - np.array(chart)[None]) ** 2, axis=2)
    first = np.ceil(np.sqrt(d2) / SCALE).astype(np.int64)
    assert np.all(((first - 1) * SCALE) ** 2 < d2) and np.all(
        d2 <= (first * SCALE) ** 2
    )
    assert record["motion"] and record["wait"] == 7
    return first, first + 7


def score(table, low, high, labels, end):
    n = labels[:, None, None]
    known = table <= end
    early = np.maximum(n + low - table, 0) * known
    late = np.maximum(table - n - high, 0) * known
    excluded = (~known) & (n + high <= end)
    return dict(
        early=int((early > 0).sum()),
        late=int((late > 0).sum()),
        max_early=int(early.max()),
        max_late=int(late.max()),
        missed_pairs=int(np.any((early + late > 0) | excluded, axis=0).sum()),
        excluded=int(excluded.sum()),
        width=float(np.mean(high - low + 1)),
    )


def run(root, second=False):
    start = 1401 if second else 901
    labels, end = np.arange(start, start + 400), start + 499
    plan = "CONTROL_PLAN.md" if second else "LATER_PLAN.md"
    path = (HERE / "extension.json").read_bytes()
    fit = json.loads(path)
    rays = json.loads((HERE / "rays.json").read_bytes())
    homes = np.setdiff1d(rays["homes"], STATIONS)
    assert len(homes) == 91
    table = thresholds(root, homes, rays["manifest"], labels, end)
    lag = table - labels[:, None, None]
    complete = table <= end
    if not complete.any(axis=0).all():
        raise ValueError("no complete delay")
    spread = np.where(complete, lag, 0).max(0) - np.where(complete, lag, end).min(0)
    out = dict(
        plan=sha256((HERE / plan).read_bytes()).hexdigest(),
        fit=sha256(path).hexdigest(),
        manifest=rays["manifest"],
        table=sha256(table.tobytes()).hexdigest(),
        complete=int(complete.sum()),
        censored=int((~complete).sum()),
        max_spread=int(spread.max()),
        over=int((spread > 7).sum()),
    )
    charts = json.loads((HERE / "waiting.json").read_bytes())["histories"]["1020040"][
        "fit"
    ]["models"]
    first = []
    for name, chart in zip(("plane", "space"), charts[1:], strict=True):
        model = fit["charts"][name]["placements"][1]
        low, high = forecasts(model, chart["coordinates"], homes)
        first.append(low)
        out[name] = score(table, low, high, labels, end)
    out["different"] = int((first[0] != first[1]).sum())
    lag_at_visit = np.array(rays["brackets"])[:, 1] - DATES[:, None]
    samples = [lag_at_visit[np.asarray(rays["homes"]) == h] for h in homes]
    low = np.array([a.min(0) for a in samples])
    high = np.array([a.max(0) for a in samples])
    out["control"] = score(table, low, high, labels, end)
    if second:
        out["padded"] = score(table, np.maximum(1, low - 3), high + 3, labels, end)
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--second", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.root, args.second), indent=1))
