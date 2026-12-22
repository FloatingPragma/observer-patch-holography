"""Conditional stress along observed charge paths. Compare to separate work meters."""

import json
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import chi2

from ..current import read as current
from ..quiet.read import ROOT
from ..balance import work
from ..cycles.prices import instruments
from .. import records

HERE = Path(__file__).parent
TAIL = 0.01 / (13 * 3 * 2 * 2 * 3)


def tracks(info, tape):
    mesh, left, right, u, v, x = current.arrangements(info, tape["lab"])
    xyz = current.chart(info["faces"]).xyz[np.array(info["faces"])].sum(1)
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    a, b = mesh.pair.T
    moves = []
    for t in range(len(u)):
        batches = current.layers(mesh, left[t], right[t])
        for index, ids in enumerate(batches):
            for e in ids[u[t, ids] != x[t, ids]]:
                i, j = int(a[e]), int(b[e])
                if u[t, e] == 1:
                    i, j = j, i
                collision = abs(u[t, e] - v[t, e]) == 2
                moves.append(
                    (t, t + index / len(batches), 1 / len(batches), i, j, collision)
                )
    return xyz, moves


def model(info, tape, rho, scene):
    xyz, moves = scene
    T = info["passes"]
    X = xyz * rho
    initial = np.array(info["initial_loads"])
    # Two columns retain each sign's contribution to the normalization.
    mass = np.stack([initial == 0, initial == 2], axis=1).astype(float)
    counts = mass.sum(0)
    centre = mass.sum(1) @ X
    yield_by_write = np.zeros((T, 2))
    birth = []
    trace = 0.0
    local = 0.0
    for t, time, slot, i, j, collision in moves:
        delta = X[j] - X[i]
        d = np.linalg.norm(delta)
        axis = delta / d
        speed = d / slot
        assert 0 < speed < 1
        m, n = mass[i].copy(), mass[j].copy()
        assert m.sum() > 0
        a = m * speed / (1 + speed)
        z = n * speed / (1 + speed)
        # 'waves' entries give energy by sign and signed propagation axis.
        if collision:
            assert n.sum() > 0 and m @ n == 0
            mass[[i, j]] = 0
            mid = (X[i] + X[j]) / 2
            meet = time + slot / 2
            waves = [
                (time, X[i], a, -1),
                (time, X[j], z, 1),
                (meet, mid, (m + n) / 2 - z, 1),
                (meet, mid, (m + n) / 2 - a, -1),
            ]
            flying = m + n - a - z
            delay = slot / 2
        else:
            assert n.sum() == 0
            mass[i] = 0
            mass[j] = m - 2 * a
            waves = [(time, X[i], a, -1), (time + slot, X[j], a, 1)]
            flying = m - a
            delay = slot
        trace += flying.sum() * speed**2 * delay * (2 * (T - time) - delay)
        debt = m + n - mass[i] - mass[j]
        total = np.zeros(2)
        momentum = np.zeros(2)
        for when, location, energy, direction in waves:
            assert (energy >= 0).all()
            total += energy
            momentum += direction * energy
            birth.append((when, location, energy.sum(), direction * axis))
        local = max(
            local,
            np.abs(total - debt).max(),
            np.abs(momentum).max(),
            np.abs(a - speed * (m - a)).max(),
            np.abs(z - speed * (n - z)).max(),
        )
        yield_by_write[t] += total
    np.testing.assert_array_equal(
        mass > 0,
        np.stack(
            [np.array(info["final_loads"]) == 0, np.array(info["final_loads"]) == 2],
            axis=1,
        ),
    )
    np.testing.assert_allclose(yield_by_write.sum(0) + mass.sum(0), counts, rtol=1e-12)
    when, locations, weights, unit = map(np.asarray, zip(*birth))
    age = T - when
    ends = locations + age[:, None] * unit
    photons = weights.sum()
    dust = mass.sum(1)
    E = counts.sum()
    np.testing.assert_allclose(weights @ unit, 0, atol=1e-12)
    np.testing.assert_allclose(dust @ X + weights @ ends, centre, atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(unit, axis=1), 1, atol=1e-12)
    assert local < 1e-12
    radii = []
    for h in (0, 319):
        init = abs(initial - 1) @ np.sum((X - X[h]) ** 2, axis=1)
        final = dust @ np.sum((X - X[h]) ** 2, axis=1) + weights @ np.sum(
            (ends - X[h]) ** 2, axis=1
        )
        # Zero initial total radial momentum. Integrate the spatial trace
        # separately along moving massive segments and outgoing null rays.
        np.testing.assert_allclose(final - init, trace + weights @ age**2, rtol=1e-10)
        radii.append([float(np.sqrt(init / E)), float(np.sqrt(final / E))])
    return yield_by_write, dict(
        ray_count=len(birth),
        initial=E,
        remaining=dust.sum(),
        fraction=photons / E,
        rms=radii,
        local_error=local,
    )


def whiten(x, y, C):
    ev, Q = np.linalg.eigh(C)
    if ev.min() <= 1e-12:
        raise ValueError("singular retained data")
    A = Q.T / np.sqrt(ev[:, None])
    return A @ x, A @ y


def assess(x, y):
    result = {}
    for tag, P in [("one", x.sum(1, keepdims=True)), ("two", x)]:
        coef, _, rank, _ = np.linalg.lstsq(P, y, rcond=None)
        v = y - P @ coef
        df = len(y) - int(rank)
        rss = float(v @ v)
        tail = float(chi2.sf(rss, df))
        result[tag] = dict(
            scales=coef.tolist(), df=df, chi2=rss, tail=tail, rejected=tail < TAIL
        )
    return result


def run():
    data = {}
    pool = defaultdict(list)
    for name, info, tape in records.cases(ROOT):
        scene = tracks(info, tape)
        loss, f, m = work.currents(info, tape)
        prices = list(work.instrument(m, f, *instruments(tape)))
        hit = (np.arange(len(loss)) > 0) & (f != 0).any(1)
        data[name] = {}
        for rho in current.RADII:
            price, geometry = model(info, tape, rho, scene)
            assert not np.any(price[(f == 0).all(1)])
            label = str(round(1 / rho))
            responses = {}
            for k, _, meters in prices:
                for sensor in ("opening", "loop", "joint"):
                    y, C = meters[sensor]
                    curve, obs = whiten(price[hit], y[hit], C[np.ix_(hit, hit)])
                    key = f"{label}/{k}/{sensor}"
                    responses[key] = assess(curve, obs)
                    pool[key].append((curve, obs))
                    assert assess(curve, curve.sum(1))["one"]["chi2"] < 1e-18
            data[name][label] = dict(
                geometry=geometry, energy=price.tolist(), reports=responses
            )
    combined = {
        k: assess(*(np.concatenate(cols) for cols in zip(*rows)))
        for k, rows in pool.items()
    }
    return dict(
        manifest=records.booking.digest(ROOT / "manifest.json"),
        threshold=TAIL,
        cases=data,
        pooled=combined,
    )


if __name__ == "__main__":
    output = run()
    (HERE / "budget.json").write_text(
        json.dumps(output, indent=1, allow_nan=False, default=float) + "\n"
    )
    for label, r in output["pooled"].items():
        values = [
            d[label.split("/")[0]]["reports"][label]["two"]
            for d in output["cases"].values()
        ]
        print(
            label,
            round(r["two"]["chi2"], 2),
            r["two"]["df"],
            r["two"]["tail"],
            sum(t["rejected"] for t in values),
        )
