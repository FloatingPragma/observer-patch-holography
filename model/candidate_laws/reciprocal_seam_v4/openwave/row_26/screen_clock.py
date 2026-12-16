"""Infer two normalized lags and relative range dilation from separated products."""

import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx
import numpy as np

from . import screen_inputs

OUT = Path(__file__).with_suffix(".json")
PANEL = (3708, 20362, 21312, 3423)


def homography(inputs, outputs):
    """Homogeneous columns (Re, Im, 1). Three for affine, four for projective."""

    def frame(points):
        q = arb_mat([[z.real, z.imag, 1] for z in points[:3]]).transpose()
        if len(points) == 3:
            return q  # Restrict to affine changes if fixed scales are assumed.
        p = points[3]
        w = q.solve(arb_mat([[p.real], [p.imag], [1]]))
        assert all(abs(w[i, 0]) > 0 for i in range(3))
        return arb_mat([[q[i, j] * w[j, 0] for j in range(3)] for i in range(3)])

    return frame(outputs) * frame(inputs).inv()


def invert(h):
    """Necessary parameters. Denominator and remaining data require validation."""
    c1 = -h[1, 2] / h[1, 0]
    n0 = h[0, 0] * c1 + h[0, 2]
    c2 = n0 / (h[2, 0] * c1 + h[2, 2])
    C, D = [acb(h[0, i], h[1, i]) * c1 / n0 for i in range(2)]
    a, b, f = C - C * C, 4 * D * (C - 1), -4 * (C + D * D)
    gap = (a.conjugate() * b).imag
    assert abs(gap) > 0
    x = -(a.conjugate() * f).imag / gap
    root = (1 - C * x * x + 2 * D * x).sqrt()
    y = root.imag / root.real
    dilation = 1 / root.real**2
    assert all(u > 0 for u in (x, y, c1, c2, dilation))
    return dict(
        first=x,
        later=y,
        square_scale=dilation,
        gain_first=1 / c1.sqrt(),
        gain_later=1 / c2.sqrt(),
        time_per_length=y / (x * dilation.sqrt()),
    )


def raw(data):
    """Select disjoint sightings only. Never use a self comparison."""
    ids, refs = np.asarray(data["ids"]), np.asarray(data["refs"])
    pairs = np.asarray(data["pairs"])
    rows = np.searchsorted(ids, refs)
    assert np.array_equal(ids[rows], refs)
    disjoint = np.all(
        pairs[:, None, :, None] != pairs[rows][None, :, None, :], axis=(2, 3)
    )
    table = np.asarray(data["columns"])
    selected = np.searchsorted(ids, PANEL)
    assert np.array_equal(ids[selected], PANEL) and disjoint[selected, 4].all()
    train = table[selected, 4]
    held = np.setdiff1d(table[disjoint], train)
    assert len(np.unique(train)) == 4
    return train, held


def calibrate(data, train, tol):
    with ctx.workprec(128):

        def component(k):
            return arb(int(k)) / data["digits"] + arb(0, tol)

        cols = []
        for i in train:
            a, b, c, d = map(component, data["ratios"][i])
            cols.append((acb(a, b) ** -2, acb(c, d) ** -2))
        return invert(homography(*zip(*cols, strict=True)))


def predict(p, first):
    """Rebuild the product law, including its projective denominator."""
    s = complex(1, p["first"]) ** 2 - 1
    v = complex(1, p["later"]) ** 2 / p["square_scale"] - 1
    k = 1 / p["square_scale"] - 1
    z = (p["gain_first"] / first) ** 2 - 1
    b = (s.real * z.imag / s.imag - z.real) / abs(s) ** 2
    a = z.imag / s.imag - 2 * s.real * b
    w = (1 + a * v + b * v * v) / (1 + a * k + b * k * k)
    out = p["gain_later"] / np.sqrt(w)
    return np.where(out.imag < 0, out, -out)


def report():
    data = screen_inputs.read()
    train, held = raw(data)
    p = {k: float(v.mid()) for k, v in calibrate(data, train, 0).items()}
    stable = calibrate(data, train[:3], 0)
    bands = calibrate(data, train, "1e-12")
    q = np.asarray(data["ratios"])[held] / data["digits"]
    z = q[:, ::2] + 1j * q[:, 1::2]
    expected = predict(p, z[:, 0])
    fixed = {k: float(v.mid()) for k, v in stable.items()}
    fixed["square_scale"] = 1.0
    changed = predict(dict(p, square_scale=1.21), z[:, 0])
    return dict(
        release=data["release"],
        manifest=data["manifest_sha256"],
        input=data["input_sha256"],
        observers=data["observers"],
        reference=data["refs"][4],
        reports=list(PANEL),
        train=train.tolist(),
        normalized=p,
        three_first=fixed["first"],
        three_later=fixed["later"],
        three_max_error=float(np.max(abs(predict(fixed, z[:, 0]) - z[:, 1]))),
        conditional_radius={k: float(v.rad()) for k, v in bands.items()},
        distinct_held=len(held),
        max_complex_error=float(np.max(abs(expected - z[:, 1]))),
        dilation_control_max=float(np.max(abs(changed - z[:, 1]))),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
