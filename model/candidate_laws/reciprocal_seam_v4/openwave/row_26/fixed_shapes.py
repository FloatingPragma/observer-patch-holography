"""Shape separation for any informative binary report of parity or the GH lottery."""

import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

from . import matched_gains as mg

OUT = Path(__file__).with_suffix(".json")


def measured(data, entry, eps, gain):
    raw = np.array(entry["frequencies"])
    lo, hi = np.array([arb(str(x), eps) for x in raw.flat]).reshape(raw.shape)
    mid, diff = (lo + hi) / 2, (hi - lo) * 6
    p, u = mid[0], diff[0] / mid[0]
    assert all(q > 0 for q in p)
    assert all(-3 < v < 6 for v in u)
    _, grad, _ = mg.sb.filters(data, gain)
    # Condition both matrices in a common, nonsingular, fixed basis.
    g, h = mg.tensors(grad.astype(float), mid.astype(float), diff.astype(float), True)
    w = np.linalg.inv(np.linalg.cholesky(g))
    _, v = np.linalg.eigh(w @ h @ w.T)
    frame = arb_mat((v.T @ w).tolist())
    assert frame.det().abs_lower() > 0
    d = np.array(frame.tolist()) @ grad
    a = (d @ diff - (d @ mid) * u) / p
    features = arb_mat([(p * a[i] * a[k]).tolist() for i in range(3) for k in range(3)])
    assert arb_mat(((a * p) @ a.T).tolist()).det() > 0
    return u, features


def matrices(panel, x, y, b):
    u, features = panel
    c = (1 + 6 * x) * (1 - b * x)
    d = (1 + 6 * y) * (1 - b * y)
    r = 1 + c + d
    first = 1 + u * x
    second = 1 + u * y
    w = 1 / (first * second)
    t = -u + u * u * (1 / first * (x * c) + 1 / second * (y * d)) / r
    g = features * arb_mat(9, 1, w.tolist())
    h = features * arb_mat(9, 1, (w * t).tolist())
    return arb_mat(3, 3, g.entries()), arb_mat(3, 3, h.entries())


def verify(panel, roots, b, cap=7):
    calls = leaves = 0

    def visit(i, j, n):
        nonlocal calls, leaves
        calls += 1
        x, y = -arb(2 * i + 1, 1) / (12 * n), arb(2 * j + 1, 1) / (2 * b * n)
        g, h = matrices(panel, x, y, b)
        if all(
            (h - g * arb(q)).det() * (-1) ** ((k + 1) // 2) > 0
            for k, q in enumerate(roots)
        ):
            leaves += 1
            return
        if n >= 2**cap:
            raise ValueError(i, j, n, [(h - g * arb(q)).det() for q in roots])
        for a in (2 * i, 2 * i + 1):
            for k in (2 * j, 2 * j + 1):
                visit(a, k, n * 2)

    visit(0, 0, 1)
    return calls, leaves


def bound(panel, roots, limits):
    x0, x1, y0, y1, z0, z1 = map(arb, roots)
    assert x0 < x1 < y0 < y1 < z0 < z1
    for b in (3, 12):
        verify(panel, roots, b)
    # The lower-gap fraction decreases with the smallest and largest
    # eigenvalues, and increases with the middle eigenvalue.
    lo = (y0 - x1) / (z1 - x1)
    hi = (y1 - x0) / (z0 - x0)
    assert lo > arb(limits[0]) and 1 - hi > arb(limits[0])
    assert hi < arb(limits[1]) or 1 - lo < arb(limits[1])


def report():
    data = mg.source.read()
    assert data["frequency_cut"] == 12 and data["site_order"] == "ABCDEFGHI"
    assert list(map(float, data["source_rates"])) == [1 / 4, 5 / 12]
    eps, gain = "2e-10", "1e-8"
    controls = [
        (4, 0, ["-1.30", "-.97", ".22", ".30", ".40", ".48"], [".05", ".18"]),
        (4, 6, ["-1.15", "-.90", ".03", ".065", ".393", ".47"], [".21", ".33"]),
        (5, 0, ["-.80", "-.61", "-.24", "-.12", ".82", "1.01"], [".22", ".43"]),
        (5, 3, ["-.75", "-.63", "-.310", "-.20", ".84", "1.02"], [".19", ".35"]),
    ]
    records = []
    with ctx.workprec(128):
        for entry, (tag, j, roots, limits) in zip(
            data["panels"], controls, strict=True
        ):
            assert (tag, j) == (entry["tag"], entry["initial_GH"])
            panel = measured(data, entry, eps, gain)
            bound(panel, roots, limits)
            records.append(
                dict(tag=tag, initial_GH=j, root_brackets=roots, gap_ratio=limits)
            )
    return dict(
        scope="All informative fixed binary channels of either the initial exchange sign or the two preparation classes. Full terminal position.",
        source=mg.source.source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        cut=12,
        probability_abs_error=eps,
        gain_abs_error=gain,
        panels=records,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
