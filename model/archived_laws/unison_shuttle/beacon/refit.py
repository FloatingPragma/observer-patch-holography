"""Can other seven-write assignments satisfy the cone comparison as well?

Default: verify the archived positions and both later windows from L3-1020040.
Use --search to fit without later data and print a replacement report.
"""

import argparse
from hashlib import sha256
from itertools import combinations, pairwise, product
import json
from math import isqrt
from pathlib import Path

import numpy as np

from . import cone
from ..transit import audit_extension, audit_later, audit_timing, later, surveys

HERE = Path(__file__).parent
STATIONS = audit_extension.STATIONS
UNIT = audit_extension.UNIT
WAIT = 7


def station_bound(info, tape):
    # For every five-write static Euclidean calibration in any dimension,
    # sum over i<j of w_i w_j D_ij² = -||sum w_i x_i||² <= 0.
    # Keep D(0,572) free, bound the remaining terms from the first 500 labels.
    table = audit_timing.earliest(info, tape)
    prior = json.loads((cone.BASE / "timing.json").read_bytes())["histories"]["1020040"]
    assert sha256(table.tobytes()).hexdigest() == prior["table"]
    w = (-2, -1, 1, 0, 2)
    assert sum(w) == 0 and tuple(audit_timing.HOMES) == STATIONS
    rows = []
    total = 0
    for i, j in combinations(range(5), 2):
        c = w[i] * w[j]
        if c == 0 or (i, j) == (0, 2):
            continue
        choices = [
            (m - n, STATIONS[a], n, STATIONS[b], m)
            for a, b in ((i, j), (j, i))
            for n, m in enumerate(table[:, a, b].tolist(), 1)
            if m <= 500
        ]
        delay, a, n, b, m = (max if c > 0 else min)(choices)
        radius = delay - 6 if c > 0 else delay
        assert radius > 0
        total += c * radius**2
        rows.append(
            dict(origin=a, depart=n, station=b, arrive=m, coefficient=c, radius=radius)
        )
    assert total == 42 and w[0] * w[2] == -2
    return dict(weights=list(w), terms=rows, strict_squared_lower=total // 2)


def topology(root, homes, expected):
    # No future outcomes: the comparison pairs are defined by the triangles.
    info, tape, digest = surveys.open_survey(root, 0)
    assert digest == expected
    faces = info["faces"]
    pairs = [
        (a, b)
        for a, b in combinations(sorted(homes), 2)
        if set(faces[a]).intersection(faces[b])
    ]
    record = json.loads((HERE / "cone.json").read_bytes())
    assert record["manifest"] == digest
    assert {tuple(row[:2]) for row in record["pairs"]} == set(
        pairs + [(b, a) for a, b in pairs]
    )
    assert len(pairs) == 322
    return pairs, station_bound(info, tape)


def search(events, old, pairs):
    """Only distances to stations, path steps and neighbour distances enter."""
    from scipy.optimize import minimize

    homes = sorted(old)
    free = sorted(set(homes) - set(STATIONS))
    rows = [homes.index(h) for h in free]
    base = np.asarray([old[h] for h in homes]) / UNIT
    stations = np.asarray([old[s] for s in STATIONS]) / UNIT
    path = [h for h, _ in events.values()]
    first, second = np.asarray(
        [(homes.index(a), homes.index(b)) for a, b in [*pairwise(path), *pairs]]
    ).T
    floor, ceiling = [], []
    for h in free:
        samples = []
        for n, (home, brackets) in events.items():
            if h == home:
                samples.append([n - brackets[s][0] for s in STATIONS])
                samples.append([brackets[s][1] - n for s in STATIONS])
        floor.append(np.maximum(0, np.max(samples, axis=0) - WAIT - 1))
        ceiling.append(np.min(samples, axis=0))
    low, high = np.asarray(floor), np.asarray(ceiling)
    margin = 0.001

    def objective(flat):
        x = base.copy()
        x[rows] = flat.reshape(len(rows), -1)
        delta = x[rows, None, :] - stations[None, :, :]
        d = np.linalg.norm(delta, axis=2)
        residual = np.minimum(d - low - margin, 0) + np.maximum(d - high + margin, 0)
        gradient = np.zeros_like(x)
        gradient[rows] = np.sum(
            delta * (residual / np.maximum(d, 1e-12))[:, :, None], axis=1
        )
        steps = x[first] - x[second]
        norms = np.linalg.norm(steps, axis=1)
        excess = np.maximum(norms - 1 + margin, 0)
        change = steps * (excess / np.maximum(norms, 1e-12))[:, None]
        np.add.at(gradient, first, change)
        np.add.at(gradient, second, -change)
        return (residual**2).sum() + (excess**2).sum(), 2 * gradient[rows].ravel()

    trial = minimize(
        objective,
        base[rows].ravel(),
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=3000, ftol=1e-15, gtol=1e-11),
    )
    fresh = np.rint(UNIT * trial.x.reshape(len(free), -1)).astype(int).tolist()
    used = {tuple(old[h]) for h in STATIONS}
    for p in fresh:
        while tuple(p) in used:
            p[0] += 1
        used.add(tuple(p))
    return dict(homes=free, positions=fresh, wait=WAIT, motion=True)


def verify(events, anchors, placement, pairs):
    """Use integer squares on each observation, including repeated homes."""
    free = sorted(set(h for h, _ in events.values()) - set(STATIONS))
    assert placement["homes"] == free and len(free) == 91
    assert placement["wait"] == WAIT and placement["motion"]
    x = dict(zip(STATIONS, anchors, strict=True))
    x.update(zip(free, placement["positions"], strict=True))
    assert len(x) == len(set(map(tuple, x.values()))) == 96
    assert all(
        len(row) == len(x[0]) and all(type(v) is int for v in row) for row in x.values()
    )

    def d2(a, b):
        return sum((i - j) ** 2 for i, j in zip(x[a], x[b], strict=True))

    for n, (h, brackets) in events.items():
        for station, (depart, arrive) in brackets.items():
            squared = d2(h, station)
            for delta in (n - depart, arrive - n):
                assert squared <= (UNIT * delta) ** 2
                if delta > WAIT:
                    assert squared > (UNIT * (delta - WAIT - 1)) ** 2
    step = max(d2(h, k) for (h, _), (k, _) in pairwise(events.values()))
    worst = max(d2(a, b) for a, b in pairs)
    assert max(step, worst) < UNIT**2
    forecast = {}
    for a, b in product(free, STATIONS):
        lag = 1 + isqrt(d2(a, b) - 1) // UNIT
        forecast[a, b] = (lag, lag + WAIT)
    return dict(max_step_squared=step, max_neighbour_squared=worst), forecast


def triangles(tables, sources, models):
    # Post hoc exact test. A path to a station bounds the distance even
    # without any upper limit on the waiting time. A fixed home gives
    # two such bounds, possibly at different departures.
    a, b = STATIONS.index(0), STATIONS.index(572)
    distance = {
        name: audit_extension.squared(model["coordinates"][a], model["coordinates"][b])
        for name, model in models.items()
    }
    witnesses = []
    for i, h in enumerate(sources):
        best = [None, None]
        common = None
        for key, table in tables.items():
            start, stop, end = audit_later.WINDOWS[key]
            for n, (u, v) in enumerate(table[:, i, [a, b]].tolist(), start):
                if max(u, v) > end:
                    continue
                for j, m in enumerate((u, v)):
                    if best[j] is None or m - n < best[j][0]:
                        best[j] = [m - n, n, m]
                if common is None or u + v - 2 * n < common[0]:
                    common = [u + v - 2 * n, n, u, v]
        upper = sum(row[0] for row in best)
        if (UNIT * upper) ** 2 < min(distance.values()):
            witnesses.append(
                dict(home=h, to_0=best[0], to_572=best[1], same_label=common)
            )
    assert [row["home"] for row in witnesses] == [242, 254]
    return dict(station_squared=distance, witnesses=witnesses)


def run(root, saved=None):
    events, models = audit_extension.read()
    digest, old = cone.coordinates()
    pairs, bound = topology(root, old["plane"], digest)
    result = dict(
        manifest=digest, scale=UNIT, ordered_pairs=len(pairs) * 2, charts={}, windows={}
    )
    forecasts = {}
    for name, model in models.items():
        p = (
            search(events, old[name], pairs)
            if saved is None
            else saved["charts"][name]["placement"]
        )
        checks, forecasts[name] = verify(events, model["coordinates"], p, pairs)
        result["charts"][name] = dict(placement=p, **checks)
    # Both assignments have now been frozen. Read the later labels at 1279.
    tables, sources, control, manifest = audit_later.replay(root, events)
    assert manifest == digest
    for key, table in tables.items():
        prior = json.loads((cone.BASE / f"{key}.json").read_bytes())
        assert prior["manifest"] == digest
        assert prior["table"] == sha256(table.tobytes()).hexdigest()
        start, stop, end = audit_later.WINDOWS[key]
        labels = np.arange(start, stop + 1)
        window = dict(
            table=prior["table"],
            complete=int(np.sum(table <= end)),
            censored=int(np.sum(table > end)),
        )
        for name, model in models.items():
            placement = result["charts"][name]["placement"]
            low, high = later.forecasts(placement, model["coordinates"], sources)
            score = later.score(table, low, high, labels, end)
            assert score == audit_later.score(
                table, sources, forecasts[name], start, end
            )
            window[name] = score
        window["different"] = sum(
            forecasts["plane"][p] != forecasts["space"][p] for p in control
        )
        window["control"] = audit_later.score(table, sources, control, start, end)
        assert window["control"] == prior["control"]
        if "padded" in prior:
            padded = {p: (max(1, lo - 3), hi + 3) for p, (lo, hi) in control.items()}
            window["padded"] = audit_later.score(table, sources, padded, start, end)
            assert window["padded"] == prior["padded"]
        result["windows"][key] = window
    result["station_bound"] = bound
    result["triangle_check"] = triangles(tables, sources, models)
    for row in result["triangle_check"]["witnesses"]:
        assert (row["to_0"][0] + row["to_572"][0]) ** 2 < bound["strict_squared_lower"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--search", action="store_true")
    args = parser.parse_args()
    if args.search:
        print(json.dumps(run(args.root), indent=1, allow_nan=False))
    else:
        saved = json.loads((HERE / "refit.json").read_bytes())
        assert saved == run(args.root, saved)
        print(
            "Both charts, all 644 ordered pairs and 364,000 later thresholds checked."
        )
