"""Matched one-write lag test on the 159 cap deployments. Observed records only."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..shape.pair import read as pair
from ..shape.read import peak, traces

HERE = Path(__file__).parent
EPS = 1e-7
ARMS = pair.settle.ARMS
BLOCKS = ("triplet", "doublet")


def geometry(first):
    faces = pair.forecast.sphere.sphere(1)
    layout = pair.reader.layout(
        dict(faces=faces.tolist(), level=1, partners=first["lab"].tolist())
    )
    J = np.zeros((42, 120), int)
    for vs, e, back in layout.rings:
        J[vs[:, None], e] = 1 - 2 * back
    distance = shortest_path(abs(J @ J.T) > 0, directed=False)
    return faces, layout, J, distance


def circle(z):
    """Unit L1 weight annihilating 1, Re z and Im z, up to roundoff."""
    p = abs(z) ** 2
    a = np.column_stack([np.ones(len(z)), z.real, z.imag])
    r = p - a @ np.linalg.lstsq(a, p, rcond=1e-12)[0]
    return float(r @ r / abs(r).sum()) if peak(r) > 1e-10 else 0.0


def exact(rows):
    """Three directed differences of squared moduli in exact binary rationals."""
    x, y, p = [], [], []
    for a, b in rows:
        u, v, r, s = map(
            Fraction, (float(a.real), float(a.imag), float(b.real), float(b.imag))
        )
        x.append(u - r)
        y.append(v - s)
        p.append(u * u + v * v - r * r - s * s)
    w = np.array([x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3)])
    if not any(w):
        raise ArithmeticError("parallel contrasts")
    w = w / sum(abs(w))
    if w @ x or w @ y:
        raise ArithmeticError("unremoved detector error")
    return float(w @ p), w.astype(float).tolist()


def quartet(y):
    # In this experiment each of the eight assignments leads to one of at
    # most four first departures. Keep the first index of each distinct answer.
    idx = np.sort(np.unique(y, return_index=True)[1])
    if len(idx) != 4:
        raise ValueError("expected four distinct readings", len(idx))
    val, w = exact([(y[i], y[idx[0]]) for i in idx[1:]])
    weights = np.array([-sum(w), *w])
    return dict(
        local=idx.tolist(),
        weight=(weights / abs(weights).sum()).tolist(),
        contrast=float(val / abs(weights).sum()),
    )


def calibrated(q, u, rotation, m):
    """With the native first rotation, a common third-label power is guaranteed."""
    # The rotation differences calibrate that common power independent of
    # the common error. Use the widest phase spacing for robustness.
    d = abs(rotation[:, None] - rotation)
    i, j = np.unravel_index(np.argmax(d), d.shape)
    minimum = (
        (max(0, abs(u[i] - u[j]) - 2 * EPS) / d[i, j]) ** 2 if d[i, j] > EPS else 0.0
    )
    delta = 6 * m * EPS
    D = abs(q["contrast"]) - 2 * m * EPS - EPS**2
    fixed = delta / D if D > delta else 1.0
    free = 1.0
    if minimum > 0 and fixed < 1:
        beta = delta * (1 + m * m / D) / minimum
        free = beta / (1 - fixed + beta)
    return dict(
        third_power_lower=float(minimum), fixed_gain=float(fixed), free_gain=float(free)
    )


def lag_bounds(D, A, m):
    """Uniform common fractional lag. Gain may vary by entire octet."""
    err = 4 * m * EPS + 2 * EPS**2
    d = D - err
    # Measured high and low fourth readings checked within EPS, plus each
    # reading may have EPS of numerical error. Identical third labels at low cost.
    delta = 6 * m * EPS
    e = 4 * m * EPS
    den = A - m * m * e / d if d > 0 else -1.0
    fixed = 2 * delta / (d - e) if d > e else 1.0
    free = 1.0
    if den > 0:
        beta = delta * (1 + 2 * m * m / d) / den
        alpha = 1 - (2 * delta + beta * e) / d
        if alpha > 0:
            free = beta / (alpha + beta)
    return dict(
        power_gap=float(max(0, d)),
        third_power_lower=float(A),
        fixed_gain=float(min(1, fixed)),
        free_gain=float(free),
    )


def collision(records, m):
    """Review all release pairs, without assuming the first rotation formula."""
    pairs = {}
    total = 0
    for tag, u, y in records:
        for a, b in combinations(range(8), 2):
            if u[a] == u[b] and abs(y[a] - y[b]) > EPS:
                total += 1
                pair = (y[a], y[b])
                pairs.setdefault(
                    pair, (tag, [a, b], max(0.0, (peak(u[:, None] - u) / 2 - EPS)) ** 2)
                )
    result = dict(pairs=total, distinct=len(pairs))
    best = EPS
    choice = None
    for subset in combinations(pairs, 3):
        x = np.array(subset)
        d = x[:, 0] - x[:, 1]
        weights = np.cross(d.real, d.imag)
        if abs(weights).sum() < 1e-12:
            continue
        val = (
            abs(weights @ (abs(x[:, 0]) ** 2 - abs(x[:, 1]) ** 2)) / abs(weights).sum()
        )
        if val > best:
            best = val
            choice = subset
    if choice is not None:
        measured, w = exact(choice)
        candidates = [pairs[k] for k in choice]
        result.update(
            rows=[[tag, idx] for tag, idx, _ in candidates],
            weight=w,
            contrast=measured,
            bounds=lag_bounds(abs(measured), min(c[2] for c in candidates), m),
        )
    return result


def report():
    keys, data, first, manifests = pair.load()
    faces, layout, J, dist = geometry(first)
    n = data["n"]
    flow = pair.gains(data["words"], data["lab"], layout.pair, n)
    G = flow.reshape(-1, 4, 6, 120)
    X = data["opening"].reshape(-1, 4, 120)
    W = data["words"].reshape(-1, 4, 6, 80, 3)
    L = data["lab"].reshape(W.shape)
    close = data["close"].reshape(-1, 4, 5, 120)
    Y = traces(data["rate"]).reshape(-1, 4, 6, 42, 2)
    # Used only for the calibrated sensitivity benchmark and a rotation check.
    mu = pair.forecast_means(layout, data["opening"], flow, np.full_like(n, 4))
    band = pair.motion.band(first)
    cost = np.sum((G[:, :, 0] @ band) ** 2, axis=-1) / 12
    panels = {}
    rows = defaultdict(list)
    errors = {}
    diagnostics = []
    best = 0.0
    for key in keys:
        section, seed, q, code = key.split(":")
        if section == "free" or code != "0":
            continue
        grid = np.array(
            [keys.index(f"{section}:{seed}:{q}:{b}") for b in range(64)]
        ).reshape(8, 8)
        coupling = Y[grid, :, :4] - mu[grid, :, :4]
        group_error = peak(coupling - errors.setdefault(seed, coupling[0, 0, 0]))
        if group_error > EPS:
            raise ValueError("broken group coupling")
        for h, lo, hi in ((47, 0, 1), (47, 3, 2), (11, 0, 2), (11, 3, 1)):
            ids = grid if h == 47 else grid.T
            gain = G[ids, hi, 0] - G[ids, lo, 0]
            change = gain[0, 0]
            if (
                np.any(gain != change)
                or np.any(J @ change)
                or np.count_nonzero(change) != 5
            ):
                raise ValueError("wrong source")
            corners = faces[h]
            changed = change != 0
            if J[corners][:, changed].any():
                raise ValueError("directly changed loop")
            gap = dist[corners][:, J[:, changed].any(1)].min(1).astype(int)
            np.testing.assert_array_equal(X[ids, lo], X[ids, hi])
            for arm in (lo, hi):
                initial = G[ids, arm, 0]
                if np.any(initial != initial[0, 0]):
                    raise ArithmeticError("different source on the same arm")
            if np.any(
                data["wins"].reshape(G.shape)[ids, lo, :3]
                != data["wins"].reshape(G.shape)[ids, hi, :3]
            ):
                raise ArithmeticError("mismatched winners")
            closing = peak(close[ids, hi, 0] - close[ids, lo, 0] - change)
            if closing > EPS:
                raise ValueError("closing shift mismatch")
            order = (L[ids, lo, :3, h] == L[ids, hi, :3, h]).all((1, 2, 3))
            words = (W[ids, lo, :3, h] == W[ids, hi, :3, h]).all((1, 2, 3))
            gains = (G[ids, lo, 1:3] == G[ids, hi, 1:3]).all((1, 2, 3))
            keep = order & words & gains
            panel = f"{seed}:{q}:{h}:{ARMS[lo]}-{ARMS[hi]}"
            panels[panel] = dict(
                retained=np.flatnonzero(keep).tolist(),
                order_misses=int((~order).sum()),
                word_misses=int((~words).sum()),
                gain_misses=int((~gains).sum()),
                source=4 if h == 11 else 7,
                corners=corners.tolist(),
                hops=gap.tolist(),
                cost=cost[ids[0, 0], [lo, hi]].tolist(),
                opening_norm_change=int(
                    np.sum(G[ids[0, 0], hi, 0] ** 2 - G[ids[0, 0], lo, 0] ** 2)
                ),
                closing_error=closing,
                common_error=group_error,
            )
            for remote in np.flatnonzero(keep):
                group = ids[remote]
                tag = f"{panel}:{remote}"
                for corner in corners:
                    for k, name in enumerate(BLOCKS):
                        y = Y[group, lo, :, corner, k]
                        z = Y[group, hi, :, corner, k]
                        diff = peak(y[:, :4] - z[:, :4])
                        current = G[group, lo, 1] @ J[corner]
                        rotation = np.exp(1j * current * (1 / 9, -1 / 6)[k])
                        design = np.column_stack([np.ones(8), rotation])
                        third = peak(
                            y[:, 2]
                            - design @ np.linalg.lstsq(design, y[:, 2], rcond=1e-12)[0]
                        )
                        if max(diff, third, peak(y[:, 1] - y[0, 1])) > EPS:
                            raise ValueError("matched comparison failed")
                        u = y[:, 2]
                        v = y[:, 3]
                        value = circle(v)
                        # Native first rotation predicts equal third magnitudes,
                        # so a phase-only difference of the third labels is a control.
                        mu0 = mu[group, lo, :, corner, k]
                        control = peak(abs(mu0[:, 2]) - abs(mu0[0, 2]))
                        if control > EPS:
                            raise ArithmeticError("not a scalar rotation")
                        sensitivity = peak(abs(mu0[:, 3]) - abs(mu0[:, 2])) / np.sqrt(3)
                        diagnostics.append(
                            [diff, third, circle(u), value, control, sensitivity]
                        )
                        label = f"{seed}:{h}:{corner}:{name}"
                        rows[label].append((tag, u, v))
                        np.testing.assert_array_equal(v, z[:, 3])
                        check = quartet(v)
                        if abs(abs(check["contrast"]) - value) > 1e-8:
                            raise ArithmeticError("power contrast disagrees")
                        if value > best:
                            best = value
                            case = dict(
                                tag=tag,
                                corner=int(corner),
                                block=name,
                                assignments=(group - grid[0, 0]).tolist(),
                                projected=value,
                                exact=check,
                                calibrated=calibrated(check, u, rotation, (3, 2)[k]),
                            )
    array = np.array(diagnostics)
    return dict(
        plan=pair.settle.digest(HERE / "PLAN.md"),
        collision_plan=pair.settle.digest(HERE / "COLLISION_PLAN.md"),
        export=pair.PIN,
        manifests={k: v for k, v in manifests.items() if k != "free"},
        groups=sum(len(v["retained"]) for v in panels.values()),
        instruments=len(array),
        max_paired=peak(array[:, 0]),
        max_rotation_fit=peak(array[:, 1]),
        max_third_circle=peak(array[:, 2]),
        max_third_modulus=peak(array[:, 4]),
        fourth_detected=int(np.sum(array[:, 3] > EPS)),
        fourth_range=[float(array[:, 3].min()), best],
        best_single_sd=peak(array[:, 5]),
        case=case,
        panels=panels,
        collisions={
            k: collision(v, 3 if k.endswith("triplet") else 2) for k, v in rows.items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
