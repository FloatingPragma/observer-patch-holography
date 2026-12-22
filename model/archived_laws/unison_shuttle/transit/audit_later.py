"""Replay the later forecasts at receiver 1279 using backwards reachability.

Run with one archive root for Shuttle L3-1020040. Recheck the control
intervals at the original visits in the same sweep as the two windows of 400 later cuts each.
"""

from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

from . import audit_extension, audit_rays, audit_timing, surveys

HERE = Path(__file__).parent
STATIONS = audit_timing.HOMES
WINDOWS = {"later": (901, 1300, 1400), "control": (1401, 1800, 1900)}
WAIT = 7


def replay(root, events):
    """One reverse sweep, with the five targets absorbing their own label."""
    info, tape, digest = surveys.open_survey(root, 1279)
    assert digest == json.loads((HERE / "rays.json").read_bytes())["manifest"]
    end = max(window[2] for window in WINDOWS.values())
    assert info["passes"] >= end
    path = audit_rays.passage(info, tape)
    assert path.tolist() == [events[t][0] for t in range(561, 751)]
    sources = sorted(set(path.tolist()) - set(STATIONS))
    assert len(sources) == 91
    adjacent = audit_timing.near(info["faces"])
    readings = np.full((len(adjacent), 5), end + 1, dtype="<i2")
    tables = {
        key: np.empty((stop - start + 1, len(sources), 5), dtype="<i2")
        for key, (start, stop, _) in WINDOWS.items()
    }
    visits = {p: [] for p in product(sources, STATIONS)}
    for t in range(end, 560, -1):
        readings[STATIONS, np.arange(5)] = t
        # A first arrival past the earlier window records only censoring.
        for key, (start, stop, cutoff) in WINDOWS.items():
            if start <= t <= stop:
                tables[key][t - start] = np.minimum(readings[sources], cutoff + 1)
        if t in events:
            home, prior = events[t]
            for j, station in enumerate(STATIONS):
                m = int(readings[home, j])
                assert m == prior[station][1] <= 900
                if home not in STATIONS:
                    visits[home, station].append(m - t)
        if t > 561:
            audit_timing.reverse(readings, tape["lab"][t - 1].tolist(), adjacent)
    for key, table in tables.items():
        start, stop, cutoff = WINDOWS[key]
        assert np.all(np.diff(table, axis=0) >= 0)
        assert np.all(table > np.arange(start, stop + 1)[:, None, None])
        assert np.all(table <= cutoff + 1)
    control = {p: (min(lags), max(lags)) for p, lags in visits.items()}
    return tables, sources, control, digest


def intervals(events, models, sources):
    extension = json.loads((HERE / "extension.json").read_bytes())
    assert extension["scale"] == audit_extension.UNIT
    assert tuple(audit_extension.STATIONS) == STATIONS
    for k, filename in (
        ("plan", "EXTRA_PLAN.md"),
        ("rays", "rays.json"),
        ("stations", "waiting.json"),
    ):
        assert extension[k] == sha256((HERE / filename).read_bytes()).hexdigest()
    result = {}
    for name in ("plane", "space"):
        anchors = dict(zip(STATIONS, models[name]["coordinates"], strict=True))
        placements = extension["charts"][name]["placements"]
        (row,) = (r for r in placements if r["wait"] == WAIT and r["motion"])
        audit_extension.certificate(events, anchors, row)
        coordinates = dict(zip(row["homes"], row["positions"], strict=True))
        result[name] = {}
        for i, j in product(sources, STATIONS):
            squared = audit_extension.squared(coordinates[i], anchors[j])
            # Ceiling after scaling. Perfect squares at a tick stay on that tick.
            lag = 1 + isqrt(squared - 1) // extension["scale"]
            result[name][i, j] = (lag, lag + WAIT)
    return result


def score(table, sources, forecast, start, end):
    early = late = max_early = max_late = excluded = width = 0
    misses = set()
    for i, h in enumerate(sources):
        for j, station in enumerate(STATIONS):
            lo, hi = forecast[h, station]
            assert 0 < lo <= hi
            width += hi - lo + 1
            for n, m in enumerate(table[:, i, j].tolist(), start):
                if m > end:
                    excluded += int(n + hi <= end)
                elif m < n + lo:
                    early += 1
                    max_early = max(max_early, n + lo - m)
                    misses.add((h, station))
                elif m > n + hi:
                    late += 1
                    max_late = max(max_late, m - n - hi)
                    misses.add((h, station))
    return dict(
        early=early,
        late=late,
        max_early=max_early,
        max_late=max_late,
        missed_pairs=len(misses),
        excluded=excluded,
        width=width / len(forecast),
    )


def measure(window, table, sources, digest, forecasts):
    start, _, end = WINDOWS[window]
    spans = []
    complete = 0
    for column in table.reshape(len(table), -1).T:
        lags = [m - n for n, m in enumerate(column.tolist(), start) if m <= end]
        complete += len(lags)
        if lags:
            spans.append(max(lags) - min(lags))
    result = dict(
        manifest=digest,
        plan=sha256((HERE / f"{window.upper()}_PLAN.md").read_bytes()).hexdigest(),
        fit=sha256((HERE / "extension.json").read_bytes()).hexdigest(),
        table=sha256(table.tobytes()).hexdigest(),
        complete=complete,
        censored=table.size - complete,
        max_spread=max(spans),
        over=sum(s > WAIT for s in spans),
        different=sum(
            forecasts["plane"][p] != forecasts["space"][p] for p in forecasts["control"]
        ),
    )
    for name, forecast in forecasts.items():
        result[name] = score(table, sources, forecast, start, end)
    return result


def run(root):
    events, models = audit_extension.read()
    tables, sources, control, digest = replay(root, events)
    forecasts = intervals(events, models, sources)
    forecasts["control"] = control
    for name, table in tables.items():
        if name == "control":
            forecasts["padded"] = {
                p: (max(1, lo - 3), hi + 3) for p, (lo, hi) in control.items()
            }
        actual = measure(name, table, sources, digest, forecasts)
        expected = json.loads((HERE / f"{name}.json").read_bytes())
        for key, value in actual.items():
            if isinstance(value, dict):
                for k, v in value.items():
                    assert expected[key][k] == v, (name, key, k, v, expected[key][k])
            else:
                assert expected[key] == value, (name, key, value, expected[key])
        print(f"{name} at 1279 matched 182,000 thresholds and {len(forecasts)} scores")
    print("1279 also matched 950 outgoing visit bounds")


if __name__ == "__main__":
    (root,) = sys.argv[1:]
    run(Path(root))
