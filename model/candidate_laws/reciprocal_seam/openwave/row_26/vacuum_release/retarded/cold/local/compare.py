"""Finite neighbourhood magnetic variance, calibrated at each depth."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual import (
    survey as dual,
)

HERE = Path(__file__).resolve().parent
DEPTHS = (1, 8, 16)
WAITS = (16, 334, 392)
R = dual.ruler.RADII
mesh = dual.mesh
Q = dual.CHARGE


def jacobi(a):
    """One application of I-L/9 with the outer ring discarded."""
    return (
        3 * a[1:-1, 1:-1]
        + a[:-2, 1:-1]
        + a[2:, 1:-1]
        + a[1:-1, :-2]
        + a[1:-1, 2:]
        + a[:-2, 2:]
        + a[2:, :-2]
    ) / 9


def local(a, m):
    """Apply 1-(1-L/9)^m to the full potential."""
    start = a
    for _ in range(m):
        a = jacobi(a)
    return start[m:-m, m:-m] - a


def initial(G, m, reach):
    idx = np.arange(-reach - m, reach + m + 1)
    d = local(G[np.ix_(idx, idx)], m)
    # A second filter at the other end gives the independently calibrated blank.
    v = local(d[reach - m - 1 : reach + m + 2, reach - m - 1 : reach + m + 2], m)
    blank = 2 * (v[1, 1] - v[2, 1])
    assert blank > 0
    # First imaginary comparison. No elliptic completion or subtraction.
    unit = np.zeros((2 * m + 1, 2 * m + 1))
    unit[m, m] = 1 / 972
    y = np.zeros_like(unit)
    for _ in range(m):
        y = unit + np.pad(jacobi(y), 1)
    assert not y[0].any()
    return d, np.pad(y, reach - m - 1), blank


def trace(G, m, radii, steps):
    reach = max(steps + int(radii.max()) + 4, 2 * m + 2)
    assert 2 * (reach + m) < len(G)
    d, y, blank = initial(G, m, reach)
    z = np.vstack(([0, 0], mesh.U))
    offsets = (
        radii[:, None, None, None] * mesh.U[0]
        + z[None, None, :, :]
        - z[None, :, None, :]
    )

    def read(a):
        p = offsets + len(a) // 2
        s = a[p[..., 0], p[..., 1]]
        return s[:, :1, :1] + s[:, 1:, 1:] - s[:, :1, 1:] - s[:, 1:, :1]

    old = np.zeros_like(d)
    cur = (d[1:-1, 1:-1] + jacobi(d)) / 2
    values = [(read(d), read(old))]
    for n in range(1, steps + 1):
        values.append((read(cur), read(y)))
        if n < steps:
            d, cur = cur, cur[1:-1, 1:-1] + jacobi(cur) - d[2:-2, 2:-2]
            old, y = y, y[1:-1, 1:-1] + jacobi(y) - old[2:-2, 2:-2]
    return blank, np.array(values).transpose(1, 0, 2, 3, 4)


def front(m, blank):
    x = dual.DIR[:, 0]
    amp = mesh.K * m * 1.5 / 9
    return (
        Q**2
        * np.pi
        * amp**2
        * (48 + 75 * x * x)
        / (256 * mesh.C * blank * R[:, None] ** 5)
    )


def panel(G, m):
    blank, (D, Y) = trace(G, m, R, max(WAITS))
    assert not Y[:17].any()
    prediction = front(m, blank)
    rows = []
    for T in WAITS:
        w = mesh.window((T - np.arange(T + 1)) * mesh.C / 64)
        response = 4 * Q**2 / blank * np.einsum("n,nrab->rb", w, (D * Y)[: T + 1]) / 6
        averaged = (response + np.roll(response, 3, axis=1)) / 2
        ratios = averaged / prediction
        rows.append(
            dict(
                wait=T,
                one=response.tolist(),
                min_ratio=ratios.min(),
                max_ratio=ratios.max(),
            )
        )
    return dict(depth=m, blank=blank, rows=rows)


def measure():
    _, _, coarse, fine = mesh.grids(1024)
    return dict(
        radii=R.tolist(),
        fine=[panel(fine, m) for m in DEPTHS],
        coarse=[panel(coarse, m) for m in DEPTHS],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = measure()
    if args.verify:
        prior = json.loads((HERE / "readings.json").read_text())
        assert data["radii"] == prior["radii"]
        for key in ("coarse", "fine"):
            for a, b in zip(data[key], prior[key], strict=True):
                assert a["depth"] == b["depth"]
                np.testing.assert_allclose(a["blank"], b["blank"], rtol=1e-9, atol=0)
                for x, y in zip(a["rows"], b["rows"], strict=True):
                    assert x["wait"] == y["wait"]
                    for field in ("one", "min_ratio", "max_ratio"):
                        np.testing.assert_allclose(
                            x[field], y[field], rtol=3e-4, atol=0
                        )
        print("Verified the bounded magnetic comparisons and gain at all three depths.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
