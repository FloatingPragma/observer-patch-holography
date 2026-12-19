"""Contrast calibration in the two active periods of the 397 return."""

import json
from math import sqrt
import numpy as np
from . import pack

TOL = 1e-8
STATION = 394
GROUPS = {
    54: (153, ("launch", "stay", "one"), ("original",), "prior"),
    55: (
        335,
        ("short", "wait", "near"),
        ("far", "original", "meter", "shortfar"),
        "launch",
    ),
}


def operator(mesh):
    # Columns send oriented imaginary trace contrasts to edge kicks.
    c = np.zeros((len(mesh.pair), mesh.corners), dtype=np.int8)
    for sites, edges, reverse in mesh.rings:
        c[edges, sites[:, None]] = np.where(reverse, -1, 1)
    size = (c != 0).sum(0)
    if not np.all((c != 0).sum(1) == 2):
        raise ValueError("open ring")
    return c, -c * (6 / size)


def trace(x):
    return x[..., ::2] + 1j * x[..., 1::2]


def coeff(x):
    return (2 * x[..., 1] - 3 * x[..., 3]) / 5


def peak(a):
    return float(np.max(abs(a), initial=0))


def pair(z):
    return [float(z.real), float(z.imag)]


def same(x, y, t):
    np.testing.assert_array_equal(x["gain"][:t], y["gain"][:t])
    for key in ("lo", "hi", "rate"):
        np.testing.assert_array_equal(x[key][:t], y[key][:t])
    np.testing.assert_array_equal(x["rate"][t], y["rate"][t])


def response(series, t):
    """Only three complex levels to estimate offset, phase and amplitude."""
    order = sorted(series)
    if len(order) != 3 or order != list(range(order[0], order[0] + 3)):
        raise ValueError(f"missing adjacent windings on {t}: {order}")
    a, b, c = [series[k] for k in order]
    if min(abs(b - a)) < 1e-6:
        raise ValueError("weak pivot")
    z = (c - b) / (b - a)
    if peak(abs(z) - 1) > TOL or min(abs(1 - z)) < 1e-5:
        raise ValueError("not a resolved rotation")
    u = (b - a) / (z - 1)

    def predict(w):
        return a + u * (z ** (w - order[0]) - 1)

    return z, predict, np.stack([abs(b - a), abs(c - b)]), abs(u)


def drift(data, c, t, corner, names, reserved):
    ref = data["original"]
    row = t - pack.FIRST
    weights = c[:, corner]

    def sample(k):
        x = data[k]
        same(ref, x, row)
        return int(weights.astype(int) @ x["gain"][row]), trace(
            x["rate"][row + 1, corner]
        )

    observed = {k: sample(k) for k in names}
    series = {w: y for w, y in observed.values()}
    z, predict, gaps, amplitude = response(series, t)
    out = {}
    for k in reserved:
        w, reading = sample(k)
        proposed = predict(w)
        gap = peak(proposed - reading)
        out[k] = dict(
            winding=w,
            proposed=[pair(q) for q in proposed],
            observed=[pair(q) for q in reading],
            max_error=gap,
        )
        if gap > TOL:
            raise ValueError("holdout miss")
    angle = np.angle(z)
    # The angle comparison is independent of the constant additive error.
    a, b = 3 * angle[0], -2 * angle[1]
    phase = dict(
        corner=corner,
        calibration={k: v[0] for k, v in observed.items()},
        z=[pair(i) for i in z],
        angles=angle.tolist(),
        increments=gaps.tolist(),
        amplitudes=amplitude.tolist(),
        gain_times_d=[float(a), float(b)],
        discrepancy=float(abs(a - b)),
        determinant_error=float(abs(z[0] ** 3 * z[1] ** 2 - 1)),
        largest_independent_distance=(gaps.max(axis=0) / sqrt(6)).tolist(),
        reserved=out,
    )
    return phase


def fit(v, y, keep):
    a, b = v[keep], y[keep]
    if np.linalg.norm(a) < 1e-8:
        raise ValueError("unresolved coefficient")
    return float((a @ b) / (a @ a))


def estimate(t, data, mesh, c, op):
    corner, names, reserved, earlier = GROUPS[t]
    phase = drift(data, c, t, corner, names, reserved)
    i = t - pack.FIRST
    here = np.flatnonzero((mesh.pair == STATION).any(axis=1))
    away = np.setdiff1d(np.arange(len(mesh.pair)), here)
    orig = data["original"]
    # Use the stay and wait arms respectively to fix the unit gain, before
    # examining the distinct previous-write intervention.
    alt = data[names[1]]
    same(orig, alt, i)
    j = (orig["gain"][i] - alt["gain"][i]).astype(float)
    raw = orig["close"][i] - alt["close"][i]
    unit = fit(j, raw, here)
    x = data[earlier]
    same(orig, x, i - 1)
    delta = orig["close"] - x["close"]
    change = orig["gain"].astype(float) - x["gain"]
    force = coeff(orig["rate"][i] - x["rate"][i])
    drive = op @ force
    y = delta[i] - delta[i - 1] - unit * change[i]
    b = fit(drive, y, here)
    # With the alternative at t-1, the previous loop contrast is identically zero.
    zero = peak(op @ coeff(orig["rate"][i - 1] - x["rate"][i - 1]))
    # Clock gain check on a distinct detector pair, one active sample later.
    later = (
        (orig["lo"][i + 1] + orig["hi"][i + 1]) - (x["lo"][i + 1] + x["hi"][i + 1])
    ) / 2
    d = np.array(phase["gain_times_d"]) / unit
    miss = y - b * drive
    evidence = dict(
        gain_reference=names[1],
        site=STATION,
        edge_ids=here.tolist(),
        corners=np.flatnonzero((op[here] != 0).any(axis=0)).tolist(),
        gain=unit,
        residual_gain=peak(raw - unit * j),
        earlier=earlier,
        force=b,
        local_force_design=drive[here].tolist(),
        local_effect=y[here].tolist(),
        residual_local=peak(miss[here]),
        residual_other=peak(miss[away]),
        omitted_local=peak(y[here]),
        omitted_other=peak(y[away]),
        delayed_design=zero,
        opening_error=peak(later - delta[i]),
        d=d.tolist(),
        bd=(b * d).tolist(),
    )
    return dict(ring=phase, measurement=evidence)


def report():
    data = pack.load()
    mesh = pack.layout()
    c, op = operator(mesh)
    return {str(t): estimate(t, data, mesh, c, op) for t in GROUPS}


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
