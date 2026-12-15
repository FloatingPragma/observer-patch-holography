"""Fixed initial exchange sign. Compare terminal response tensors at cut twelve."""

import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

from . import matched_gains as matched

OUT = Path(__file__).with_suffix(".json")


def tensors(filters, mid, diff):
    p = mid[0]
    odd = p + diff[0] / 3
    even = p - diff[0] / 6
    assert all(v > 0 for v in odd) and all(v > 0 for v in even)
    u = diff[0] / p
    a = (filters @ diff - (filters @ mid) * u) / p
    w = p * p * p / (18 * even * odd)
    return (a * w) @ a.T, (a * (w * (-u))) @ a.T


def compare(data, entry, eps, gain_error):
    values = np.array(entry["frequencies"])
    lo, hi = np.array([arb(str(x), eps) for x in values.flat]).reshape(values.shape)
    mid, diff = (lo + hi) / 2, 6 * (hi - lo)
    assert all(x > 0 for x in (mid + diff / 3).flat)
    assert all(x > 0 for x in (mid - diff / 6).flat)
    _, filters, _ = matched.sb.filters(data, gain_error)
    g, h = tensors(filters.astype(float), mid.astype(float), diff.astype(float))
    w = np.linalg.inv(np.linalg.cholesky(g))
    estimates, v = np.linalg.eigh(w @ h @ w.T)
    f = arb_mat((v.T @ w).tolist())
    assert f.det().abs_lower() > 0
    g, h = tensors(np.array(f.tolist()) @ filters, mid, diff)
    g, h = arb_mat(g.tolist()), arb_mat(h.tolist())
    assert g.det() > 0
    t = (g.inv() * h).trace() + 9
    # The shift 3g is removed analytically before testing the six determinants.
    boxes = []
    for i, nom in enumerate(estimates):
        radius = arb(22 if i == 0 else 10) / 100000
        x = arb(float(nom))
        for sign in (-1, 1):
            assert (h - g * (x + sign * radius)).det() * sign * (-1) ** (i + 1) > 0
        boxes.append(arb(x, radius))
    a, b, c = boxes
    assert a < b < c and (b - a < c - b or b - a > c - b)
    return t, min(b - a, c - b) / (c - a)


def report():
    data = matched.source.read()
    baseline = json.loads(matched.OUT.read_text())
    eps = baseline["probability_abs_error"]
    gain_error = baseline["gain_abs_error"]
    assert data["frequency_cut"] == 12
    limits = [
        (4, 0, ["8.603", "8.604"], ["0.13763", "0.13800"]),
        (4, 6, ["8.435", "8.436"], ["0.2510", "0.2515"]),
        (5, 0, ["9.014", "9.016"], ["0.2983", "0.2990"]),
        (5, 3, ["8.914", "8.916"], ["0.2445", "0.2451"]),
    ]
    cases = []
    with ctx.workprec(128):
        for item, (tag, j, trace, gap) in zip(data["panels"], limits, strict=True):
            assert (item["tag"], item["initial_GH"]) == (tag, j)
            t, r = compare(data, item, eps, gain_error)
            cases.append(
                dict(
                    tag=tag,
                    initial_GH=j,
                    trace=matched.sb.bound(t, trace),
                    gap_ratio=matched.sb.bound(r, gap),
                )
            )
        all_cases = baseline["cases"] + cases
        gaps = sorted(tuple(map(arb, x["gap_ratio"])) for x in all_cases)
        assert len(gaps) == 12 and all(q[1] < z[0] for q, z in zip(gaps, gaps[1:]))
    return dict(
        scope="Initial parity disclosed given terminal position, unscaled, at cut 12.",
        source=matched.source.source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        comparison=matched.OUT.name,
        probability_abs_error=eps,
        gain_abs_error=gain_error,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
