"""Conditional central timing with a uniform allowance on each radar boundary."""

import json
import numpy as np
from . import clock, radial


def tracks(key):
    h, tape, _ = clock.read(key)
    _, _, _, _, home, bins, _, mask, queries = radial.select(h, tape, key)
    out = []
    for k, col in enumerate(mask.T):
        if not col.any():
            continue
        z = np.flatnonzero(col)
        if not col[z[0] : z[-1] + 1].all():
            raise ValueError("separated segments")
        t = np.arange(z[0], z[-1] + 2)
        j = home[t - 1, k]
        x = np.column_stack([t, j, bins[t, j]]).astype(int)
        if x[0, 2] == 0 or x[-1, 3] == len(bins):
            raise ValueError("censored end")
        out.append(x)
    if sum(len(x) - 1 for x in out) != sum(k[0] - v[0] for k, v in queries.items()):
        raise ValueError("unmatched release intervals")
    return out


def parked(x):
    t, j, p, f = x.T
    u, v = p - t, f - t
    if not j.all():
        return int(max(-1 - u.min(), v.max() - 1))
    return max(0, int(u.max() - u.min()) - 1, int(v.max() - v.min()) - 1) / 2


def witness(x):
    t, j, p, f = x.T
    i, k = np.triu_indices(len(t), 1)
    # Maximum possible difference in P, F at zero allowance, allowing
    # subsequent enlargement by h for each nonaxis endpoint.
    a = p[k] - p[i] + (j[k] != 0)
    b = f[k] - f[i] + (j[i] != 0)
    n = (j[i] != 0).astype(int) + (j[k] != 0)
    y = np.sqrt((a - b) ** 2 + 4 * (k - i) ** 2) - (a + b)
    if (y[n == 0] > 0).any():
        raise ValueError("axis conflict")
    w = np.maximum(0, y / (2 * np.maximum(1, n)))
    z = w.argmax()
    return float(w[z]), x[[i[z], k[z]]].tolist()


def feasible(x, h, grid):
    from scipy.optimize import linprog
    from scipy import sparse

    t, j, p, f = x.T
    n = len(t)
    # Every chord lies above the convex function 1/u. Use all chords
    # with positive knots. The first and last slope extend outwards.
    knots = np.geomspace(1 / 8, 8, grid + 1)
    a, b = knots[:-1], knots[1:]
    slopes = 1 / (a * b)
    bound = 1 / a + 1 / b
    diff = sparse.diags([1.0, -1.0], [0, 1], shape=(n - 1, n))
    C = sparse.kron(np.column_stack([slopes, np.ones(len(slopes))]), diff)
    ident = sparse.eye(n)
    u = np.where(j == 0, t, p - h)
    v = np.where(j == 0, t, f - 1 - h)
    bounds = np.vstack(
        [np.c_[u, np.where(j == 0, t, p + 1 + h)], np.c_[v, np.where(j == 0, t, f + h)]]
    )
    A = sparse.vstack([C, sparse.hstack([ident, -ident])])
    stretch = np.full(n - 1, 1 + 1e-6)
    anchors = np.flatnonzero(j == 0)
    if len(anchors) > 1:
        stretch[anchors[0] : anchors[-1]] = 1
    z = np.r_[-np.outer(bound, stretch).ravel(), np.zeros(n)]
    ans = linprog(np.zeros(2 * n), A_ub=A, b_ub=z, bounds=bounds)
    if not ans.success:
        return None
    return ans.x.reshape(2, n)


SCALE = 1000000
WIDTH = {"1963001": 1403200, "1973001": 2243600}
FILE = clock.packet.HERE / "placements.npz"


def direct(x):
    t, j, p, f = x.T
    if not j.all():
        return np.vstack([t, t]) * SCALE
    du, dv = p - t, f - t
    a = (du.max() + du.min() + 1) * (SCALE // 2)
    b = (dv.max() + dv.min() - 1) * (SCALE // 2)
    return np.vstack([t * SCALE + a, t * SCALE + b])


def check(x, y, width):
    # Python integers for all products. No solver tolerance enters.
    if y.shape != (2, len(x)) or y.dtype != np.int64:
        return False
    old = None
    for (t, j, p, f), (u, v) in zip(x.tolist(), y.T.tolist(), strict=True):
        if not (
            p * SCALE - width <= u <= (p + 1) * SCALE + width
            and (f - 1) * SCALE - width <= v <= f * SCALE + width
            and u <= v
        ):
            return False
        if j == 0 and not u == v == t * SCALE:
            return False
        if old:
            a, b = u - old[0], v - old[1]
            if min(a, b) <= 0 or a * b < SCALE**2:
                return False
        old = (u, v)
    return True


def construct(dest):
    data = {}
    for key, w in WIDTH.items():
        for k, x in enumerate(tracks(key)):
            if check(x, direct(x), w):
                continue
            for g in (16, 64, 256, 512):
                z = feasible(x, (w - 3) / SCALE, g)
                if z is None:
                    continue
                y = np.rint(z * SCALE).astype(np.int64)
                if check(x, y, w):
                    data[key + "_" + str(k)] = y
                    break
            else:
                raise ValueError((key, k, x))
    np.savez_compressed(dest, **data)


def verify():
    result = {}
    with np.load(FILE, allow_pickle=False) as data:
        used = set()
        for key, w in WIDTH.items():
            xs = tracks(key)
            pair = [witness(x) for x in xs]
            limit, two = max(pair)
            center = next(x for x in xs if witness(x)[1] == two)
            low = (np.sqrt(409) - 9) / 8 if key == "1963001" else (np.sqrt(90) - 5) / 2
            if key == "1963001":
                proof = center[np.isin(center[:, 0], [27, 28, 33])].tolist()
                if proof != [[27, 422, 20, 36], [28, 422, 20, 38], [33, 428, 21, 40]]:
                    raise ValueError("different triple")
            else:
                proof = two
                if proof != [[7, 1027, 1, 18], [16, 1027, 2, 25]]:
                    raise ValueError("different limiting pair")
            moving = 0
            for k, x in enumerate(xs):
                q = key + "_" + str(k)
                y = direct(x)
                if not check(x, y, w):
                    moving += 1
                    used.add(q)
                    y = data[q]
                if not check(x, y, w) or not check(
                    x, direct(x), int(parked(x) * SCALE)
                ):
                    raise ValueError((key, k))
            result[key] = dict(
                tracks=len(xs),
                legs=sum(len(x) - 1 for x in xs),
                pair_exclusions_at_one=sum(a > 1 for a, _ in pair),
                pair_lower=limit,
                limiting=proof,
                lower=low,
                upper=w / SCALE,
                needs_motion=moving,
                stationary_lower=max(map(parked, xs)),
                scale=SCALE,
            )
        if used != set(data.files):
            raise ValueError("wrong placement set")
    return result


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        construct(sys.argv[1])
    else:
        print(json.dumps(verify(), indent=2))
