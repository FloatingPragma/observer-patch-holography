"""One fixed terminal reader across several free-release durations."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..row_13 import intact

STOPS = np.arange(48, 80, 4)
SCALE = 10**11
AMP = 0.00035


def blocks(record):
    # Keep original integer components for the Gram certificates.
    data = [
        intact.e.decode(record["series"][str(t)]["banks"]["multiple"]) for t in STOPS
    ]
    assert all(x.shape == (24, 12) for x in data)
    return [x[:, :6] for x in data], [x[:, 6:] for x in data]


def integer_form(x):
    z = np.block([[x.real, -x.imag], [x.imag, x.real]])
    assert (abs(z) < SCALE).all() and np.array_equal(z, np.rint(z))
    w = z.astype(np.int64).astype(object)
    assert sum(a * a for a in w[:, : x.shape[1]].flat) < (13 * SCALE // 1000) ** 2
    return w


def positive(a):
    """Fraction-free leading minors on the real representation."""
    assert np.array_equal(a, a.T)
    previous = 1
    while len(a):
        pivot = a[0, 0]
        if pivot <= 0:
            raise ValueError("Insufficient rank or precision")
        left = pivot * a[1:, 1:] - a[1:, :1] * a[:1, 1:]
        assert not (left % previous).any()
        a = left // previous
        previous = pivot


def certify(x, diagonal):
    """Test (x/SCALE)† (x/SCALE) > diag(diagonal)/SCALE² by exact pivots."""
    w = integer_form(x)
    positive(w.T @ w - np.diag(np.array(diagonal * 2, dtype=object)))


def unknown_age(f, d):
    b = np.column_stack(d[:3])
    rows = []
    weights = []
    for start in (0, 3):
        frames = [v[:, start : start + 3] for v in f[:3]]
        for i, j in combinations(range(3), 2):
            w = np.column_stack((b, frames[i], frames[j]))
            certify(w, [4 * 10**12] * 24)
            rows.append(
                dict(
                    launch="N" if start == 0 else "P",
                    counts=STOPS[[i, j]].tolist(),
                    sigma=float(np.linalg.svd(w / SCALE, compute_uv=False)[-1]),
                )
            )
        a = integer_form(np.column_stack(frames))
        weights.append(a @ a.T)
    # Conditional odds with fair draws of class, age and minority position.
    n, p = weights
    w = integer_form(b)
    penalty = 10000 * (w @ w.T) - 5 * 10**14 * np.eye(48, dtype=object)
    positive(4 * n - p + penalty)
    positive(97 * p - 3 * n + penalty)
    return dict(class_pairs=rows, posterior_N_bounds=[0.2, 0.97])


def ports(z):
    return np.column_stack(((1 + z.real) / 2, (1 + z.imag) / 2)).tolist()


def fixed_three(f, d):
    b = np.column_stack(d[:3])
    p = np.eye(24) - b @ np.linalg.pinv(b)
    frames = []
    for v in f[:3]:
        # For every x,y, ||B y + F x||² > 3.6e-9 ||x||² plus margin.
        certify(np.column_stack((b, v)), [4 * 10**11] * 18 + [364 * 10**11] * 6)
        frames.append(p @ v / SCALE)
    r = frames[0][:, 0] / np.linalg.norm(frames[0][:, 0])
    a = np.exp(1j * STOPS[:3] / 9) * [np.vdot(r, v[:, 0] / SCALE) for v in f[:3]]
    return dict(
        minimum_pass=[
            float(np.linalg.svd(x, compute_uv=False)[-1] ** 2) for x in frames
        ],
        plus=ports(a),
        relative_per_sweep=(-np.angle(a[1:] / a[:-1])).tolist(),
    )


def unit_reader(z, phase):
    # z already includes physical scale. Add an unseen direction for unit norm.
    target = AMP * np.exp(1j * (phase - STOPS / 9))
    row = np.r_[target, np.zeros(8)] @ np.linalg.pinv(z)
    length = np.linalg.norm(row)
    assert length < 1
    extra = np.linalg.qr(z, mode="complete")[0][:, -1]
    return row.conj() + np.sqrt(1 - length**2) * extra


def read(mounted=False):
    raw = Path(intact.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    assert record["manifest"] == intact.e.m.source(mounted)[0]["manifest_sha256"]
    assert all(record[k] == v for k, v in intact.e.m.route(12, mounted).items())
    f, d = blocks(record)
    windows = []
    for j in range(5):
        w = np.column_stack(d[j : j + 4])
        certify(w, [10**12] * 24)
        windows.append(float(np.linalg.svd(w / SCALE, compute_uv=False)[-1]))
    # One N_A column, eight stops. Target a constant amplitude, any phases.
    z = np.column_stack([v[:, 0] for v in f + d])
    certify(z, [99 * 10**14] * 8 + [10**14] * 8)
    z /= SCALE
    controls = []
    for price in (0, 1):
        r = unit_reader(z, -price * (STOPS - STOPS[0]) / 4)
        a = np.exp(1j * STOPS / 9) * (r.conj() @ z[:, :8])
        controls.append(dict(relative_per_sweep=price, plus=ports(a)))
    return dict(
        manifest=record["manifest"],
        intact_sha256=sha256(raw).hexdigest(),
        holders=record["holders"],
        counts=STOPS.tolist(),
        four_stop_sigma=windows,
        first_three=fixed_three(f, d),
        unknown_age=unknown_age(f, d),
        single_launch_controls=controls,
    )


if __name__ == "__main__":
    intact.e.cli(read, __file__)
