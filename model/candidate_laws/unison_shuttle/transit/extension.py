"""Extend the frozen five-station charts along a measured Shuttle passage."""

from hashlib import sha256
import json

import numpy as np

from .ranges import HERE, STATIONS
from .rays import DATES, KEY
from .waiting import SCALE


def charts():
    record = json.loads((HERE / "rays.json").read_bytes())
    table = np.array(record["brackets"], dtype="<i2")
    assert sha256(table.tobytes()).hexdigest() == record["digest"]
    assert record["stations"] == list(STATIONS)
    data = json.loads((HERE / "waiting.json").read_bytes())["histories"][KEY]
    assert data["manifest"] == record["manifest"]
    _, plane, space = data["fit"]["models"]
    assert plane["wait"] == space["wait"] == 5
    for name, fit, sign in (
        ("plane", plane, 0),
        ("space", space, 0),
        ("growing", space, -1),
    ):
        yield (
            name,
            np.array(fit["coordinates"], np.int64),
            sign,
            np.array(record["homes"]),
            table.astype(np.int64),
        )


def bounds(table, sign, s=5):
    def clock(n):
        return n * (SCALE + n * sign)

    t = DATES[:, None]
    last, f = table[:, 0], table[:, 1]
    low = np.maximum(clock(t - s) - clock(last + 1), clock(f - s - 1) - clock(t))
    high = np.minimum(clock(t) - clock(last), clock(f) - clock(t))
    return low, high, np.diff(clock(DATES))


def collapse(homes, lo, hi):
    ids, inv = np.unique(homes, return_inverse=True)
    low = np.full((len(ids), 5), -100 * SCALE)
    high = -low
    np.maximum.at(low, inv, lo)
    np.minimum.at(high, inv, hi)
    return ids, inv, low, high


def search(x, homes, lo, hi, delta, motion=True):
    from scipy.optimize import minimize

    ids, inv, low, high = collapse(homes, lo, hi)
    known = np.array([i for i, h in enumerate(ids) if h in STATIONS])
    free = np.setdiff1d(np.arange(len(ids)), known)
    stations = x / SCALE
    locked = stations[[STATIONS.index(ids[k]) for k in known]]
    floor = np.maximum(0, low / SCALE)
    u = high / SCALE
    a, b = inv[:-1], inv[1:]
    margin = 0.002

    def cost(flat):
        p = np.empty((len(ids), x.shape[1]))
        p[known] = locked
        p[free] = flat.reshape(len(free), -1)
        r = p[:, None, :] - stations[None, :, :]
        d = np.linalg.norm(r, axis=-1)
        e = np.maximum(d - u + margin, 0) + np.minimum(d - floor - margin, 0)
        e[known] = 0
        val = np.sum(e * e)
        grad = np.sum(r * (e / np.maximum(d, 1e-12))[:, :, None], axis=1)
        if motion:
            v = p[a] - p[b]
            length = np.linalg.norm(v, axis=1)
            err = np.maximum(length - delta / SCALE + margin, 0)
            val += np.sum(err * err)
            dv = v * (err / np.maximum(length, 1e-12))[:, None]
            np.add.at(grad, a, dv)
            np.add.at(grad, b, -dv)
        return val, 2 * grad[free].ravel()

    center = (floor + u) / 2
    target = np.sum(stations**2, axis=1)[None, :] - center**2
    est = (target - target[:, :1]) @ np.linalg.pinv(2 * stations.T)
    rng = np.random.default_rng(19001)
    best = np.inf
    for j in range(28):
        initial = (
            est
            if j == 0
            else np.clip(est, -10, 10) * 0.15 + rng.normal(0, 4, size=est.shape)
        )
        result = minimize(
            cost,
            initial[free].ravel(),
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=1000, ftol=1e-14, gtol=1e-10),
        )
        if result.fun < best:
            pos = np.empty_like(est)
            pos[known] = locked
            pos[free] = result.x.reshape(len(free), -1)
            best = result.fun
        if best < margin**2 / 4:
            break
    return best, np.rint(pos * SCALE).astype(np.int64)


def norm2(x):
    return sum(int(a) ** 2 for a in x)


def obstruction(x, ids, L, H, home, j, k, divisor=1, step=None):
    """Eliminate an unknown point by completing a square at the given weights."""
    i = list(ids).index(home)
    r, s = int(H[i, 0]), int(H[i, 2])
    if step is not None:
        assert home == 195
        s = min(s, int(H[list(ids).index(197), 2]) + int(step))
    target = int(L[i, 1])
    a, b = x[2], x[1]
    assert np.all(x[0] == 0) and target > 0 and j + k > divisor > 0
    D = j + k - divisor
    numerator = D * (divisor * norm2(b) + j * r * r + k * (s * s - norm2(a))) + norm2(
        k * a - divisor * b
    )
    denominator = D * divisor
    gap = denominator * target**2 - numerator
    assert gap > 0
    return dict(
        home=home,
        weights=[j, k, divisor],
        radii=[r, s],
        strict_lower=target,
        upper_numerator=numerator,
        upper_denominator=denominator,
        gap=gap,
    )


def placement(x, homes, table, wait, motion):
    lo, hi, dt = bounds(table, 0, wait)
    ids, inv, L, H = collapse(homes, lo, hi)
    _, pos = search(x, homes, lo, hi, dt, motion)
    taken = set(map(tuple, x))
    adjustments = []
    # Rounding or identical constraints can give collisions. Choose distinct
    # integer sites and certify *after* this choice. No minimum size is inferred.
    for i, h in enumerate(ids):
        if h in STATIONS:
            assert np.array_equal(pos[i], x[STATIONS.index(h)])
            continue
        start = pos[i, 0]
        while tuple(pos[i]) in taken:
            pos[i, 0] += 1
        if start != pos[i, 0]:
            adjustments.append([int(h), int(pos[i, 0] - start)])
        taken.add(tuple(pos[i]))
    assert len(taken) == len(set(ids) | set(STATIONS))
    for p, floor, u in zip(pos, L, H, strict=True):
        for j, z in enumerate(x):
            assert int(u[j]) >= 0 and norm2(p - z) <= int(u[j]) ** 2
            assert floor[j] < 0 or norm2(p - z) > int(floor[j]) ** 2
    steps = [norm2(v) for v in np.diff(pos[inv], axis=0)]
    if motion:
        assert max(steps) < SCALE**2
    return dict(
        wait=wait,
        motion=motion,
        homes=ids.tolist(),
        positions=pos.tolist(),
        shifts=adjustments,
        max_squared_step=max(steps),
        non_timelike=sum(a >= SCALE**2 for a in steps),
    )


def run():
    data = dict(
        plan=sha256((HERE / "EXTRA_PLAN.md").read_bytes()).hexdigest(),
        rays=sha256((HERE / "rays.json").read_bytes()).hexdigest(),
        stations=sha256((HERE / "waiting.json").read_bytes()).hexdigest(),
        scale=SCALE,
        charts={},
    )
    for name, x, g, h, b in charts():
        lo, hi, dt = bounds(b, g)
        ids, _, L, H = collapse(h, lo, hi)
        assert list(h[589 - DATES[0] : 591 - DATES[0]]) == [197, 195]
        five = [
            obstruction(x, ids, L, H, 195, 16, 1, 2)
            if g
            else obstruction(x, ids, L, H, 195, 7, 1),
            obstruction(x, ids, L, H, 197, 8, 5),
        ]
        out = dict(five=five, placements=[])
        if g:
            i = list(ids).index(197)
            reach = int(H[i, 0] + H[i, 2])
            gap = norm2(x[2]) - reach**2
            assert gap > 0
            out["any_wait"] = dict(home=197, reach=reach, gap=gap)
        else:
            lo, hi, dt = bounds(b, 0, 6)
            ids, _, L, H = collapse(h, lo, hi)
            out["six"] = obstruction(x, ids, L, H, 195, 31, 8, step=dt[589 - DATES[0]])
            out["placements"] = [
                placement(x, h, b, 6, False),
                placement(x, h, b, 7, True),
            ]
        data["charts"][name] = out
    return data


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
