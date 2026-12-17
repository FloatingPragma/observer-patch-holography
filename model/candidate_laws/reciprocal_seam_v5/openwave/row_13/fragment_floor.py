"""An electric-only price test against any independent colour fragments."""

import json

import numpy as np

from ..row_14 import uniform as u
from . import colour_guard as guard

# Parked label: electric ceiling, two fragment floors, dual coefficients.
TEST = {
    4: (0.8111, (0.822, 2.480), (0.10, 1.10)),
    5: (0.993, (1.011, 2.130), (0.20, 1.25)),
}
ERROR = np.array([0.0014, 0.0021])
OUTSIDE = 0.00025


def certify(x, prices, mask, witness, floor, multiplier):
    """No deletion of off-diagonals in the witness, even at a late split."""
    # Cap the high lines at the 129th value. Factor only the low-rank correction.
    order = prices.argsort()
    cap = prices[order[128]]
    low = order[:128]
    y = x[:, low] * np.sqrt(cap - prices[low])
    base = cap - floor
    assert base > multiplier / 2
    z = y.reshape(252, 5, -1)[mask]
    diff = np.linalg.inv(base * np.eye(5) + multiplier * witness) - np.eye(5) / base
    reduced = np.eye(len(low)) - (y.conj().T @ y) / base
    reduced -= z.reshape(-1, 128).conj().T @ (diff @ z).reshape(-1, 128)
    root = np.linalg.cholesky(reduced - 0.0001 * np.eye(len(low)))
    assert (
        np.linalg.norm(reduced - 0.0001 * np.eye(len(low)) - root @ root.conj().T)
        < 1e-9
    )


def trial(g, frame, held, r, f, matched):
    ceiling, floor, multiplier = TEST[held]
    keep = g.data[0][:, 9] == held
    ids = np.repeat(keep, 5)
    charges = np.asarray(u.profile.v5.Q)[g.data[0][keep, :9]]
    mask = ((charges == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
    assert mask.sum() == 81
    cuts = g.data[3][keep, :9]
    electric = np.repeat((cuts**2).sum(1) / 27, 5)
    assert max(electric) < 7
    steps = [
        (g.layer(k)[ids][:, ids], g.generator(k)[ids][:, ids])
        for k in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    x = v
    e = electric @ (abs(v) ** 2)
    j = np.zeros_like(e)
    for gate, h in steps:
        np.testing.assert_allclose(e, electric @ (abs(x) ** 2), rtol=0, atol=1e-9)
        j += (x.conj() * (h @ x - (electric / 4)[:, None] * x)).sum(0).real
        x = gate @ x
    star = e.argmin()
    assert star == j.argmin()
    other = np.arange(len(e)) != star
    prices = np.stack([e, j])
    # f is the unnormalised symmetric colour tensor from the two-setting check.
    tag = frame[matched].T @ frame[matched]
    b_ray = np.outer(frame.T @ f, frame.T @ f) / 1152
    np.testing.assert_allclose(b_ray, 3 * tag, rtol=0, atol=1e-12)
    witness = b_ray - np.eye(5) / 2
    x = v
    for gate, _ in steps:
        for price, low, k in zip(prices, floor, multiplier, strict=True):
            certify(x, price, mask, witness, low, k)
        x = gate @ x
    # A control keeps the whole weak-layout density, including off-diagonals.
    y = v[:, star].reshape(-1, 5)
    split = guard.sign([0, 2, 4]) * guard.sign([1, 3, 5])
    det = frame.T @ split / 6
    control = np.kron(y, det[:, None])
    np.testing.assert_allclose(frame @ det, split / 6, atol=1e-12, rtol=0)
    weight = (abs(v.conj().T @ control) ** 2).sum(1)
    h = np.linalg.norm(y[mask]) ** 2
    t = np.linalg.norm(y[mask] @ frame[matched].T) ** 2
    assert abs(det @ witness @ det) < 1e-12 and abs(det @ tag @ det - 1 / 6) < 1e-12
    # Predict a second delayed experiment from only the electric ceiling and W.
    mass = (abs(v.reshape(252, 5, -1)) ** 2).sum(1)
    shells = mass.T @ (charges @ np.eye(5)[r]) / 3
    signs = np.sign(shells[star])
    delta = ceiling + ERROR[0] - (1 - OUTSIDE) * e[star]
    assert delta > 0

    def slope(z):
        return np.maximum(
            0, ((z[other] - z[star]) / (e[other] - e[star])[:, None]).max(0)
        )

    budget = (1 - OUTSIDE) * abs(shells[star]) - delta * slope(-signs * shells)
    budget -= (OUTSIDE + 0.00023) * np.bincount(r)
    j_max = j[star] + delta * slope(j[:, None])[0] + 13 * OUTSIDE + ERROR[1]
    return {
        "minimum": u.record(prices[:, star]),
        "next": u.record(prices[:, other].min(1)),
        "control": u.record(prices @ weight),
        "layout_tags_control_tags": u.record(np.array([h, t, h / 6])),
        "shells": u.record(shells[star]),
        "signed_shell_bounds": u.record(signs * budget),
        "ceiling": u.record(np.array([ceiling, j_max])),
        "split_floor": u.record(
            floor - ERROR - OUTSIDE * (np.array(floor) + np.array(multiplier) / 2)
        ),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    r = u.radii(reg["holders"])
    g = u.profile.source.guide(False)
    frame = u.embedding(g)
    f, matched = guard.certificate()
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "draws": u.DRAWS,
        "width": u.WIDTH,
        "unit": u.UNIT,
        "price_columns": ["electric", "exchange"],
        "N": trial(g, frame, 4, r, f, matched),
        "P": trial(g, frame, 5, r, f, matched),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
