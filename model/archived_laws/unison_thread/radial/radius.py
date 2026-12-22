"""Project out time-independent offsets and allow new positive gain at each cut."""

import json
from itertools import combinations

import numpy as np

from .. import run, window
from . import project

HERE = project.HERE
PAD = 1e-7
BANDS = len(project.CUTS) + 1


def layer(power, nu):
    """Weights and powers of s in a single band's normalized radial response."""
    return power * (1 + nu) / power.sum(axis=1, keepdims=True), nu


def ratios(low, high, s):
    if s == 0:
        return 0.0, 0.0
    curves = [(w @ (s**degree)) for w, degree in (low, high)]
    ratio = curves[1] / curves[0]
    return float(ratio.min()), float(ratio.max())


def support(low, high, x, y):
    """Conservative bounds for the union of all contributing radii."""
    if min(x[1], y[1]) <= 0:
        return {"inconsistent": True}
    minimum = max(0.0, y[0] / x[1])
    maximum = None if x[0] <= 0 else y[1] / x[0]
    if ratios(low, high, 1.0)[1] < minimum:
        return {"inconsistent": True}

    # Only evaluate at s>=2^-20, then round the inferred interval outwards.
    def inverse(target, index):
        if target is None or target >= ratios(low, high, 1.0)[index]:
            return 1.0
        a, b = 0.0, 1.0
        for _ in range(20):
            s = (a + b) / 2
            if ratios(low, high, s)[index] < target:
                a = s
            else:
                b = s
        return a if index == 1 else b

    return dict(
        ratio_min=minimum,
        ratio_max=maximum,
        max_at_least=inverse(minimum, 1),
        min_at_most=inverse(maximum, 0),
    )


def compare(a, b, power, nu, z):
    ix = np.searchsorted(project.CUTS, nu)
    sub = [power[:, ix == k] for k in (a, b)]
    sums = np.stack([u.sum(axis=1) for u in sub], axis=1)
    keep = (sums > 1e-12).all(axis=1)
    if not keep.any():
        raise ValueError("no informative time pairs")
    sums = sums[keep]
    w = 1 / (1 / sums).sum(axis=1)
    w /= w.sum()
    scale = w[:, None] / sums
    se = np.sqrt(6 * (w[:, None] * scale).sum(axis=0))
    means = (scale * z[keep][:, [a, b]]).sum(axis=0)
    bounds = np.stack([means - 4 * se - PAD, means + 4 * se + PAD], axis=1)
    curves = [layer(u[keep], nu[ix == k]) for u, k in zip(sub, (a, b), strict=True)]
    extent = support(*curves, *bounds)
    return dict(
        bands=[a + 1, b + 1],
        pairs=int(keep.sum()),
        gains=means.tolist(),
        se=se.tolist(),
        zero_outside=(np.abs(means) > 4 * se + PAD).tolist(),
        unit_inside=(np.abs(means - 1) <= 4 * se + PAD).tolist(),
        **extent,
    )


def envelope(rows):
    if any(t.get("inconsistent") for t in rows):
        return {"inconsistent": True}
    lower = max(rows, key=lambda r: r["max_at_least"])
    upper = min(rows, key=lambda r: r["min_at_most"])
    outer = lower["max_at_least"]
    inner = upper["min_at_most"]
    return dict(
        max_at_least=outer,
        outer_from=lower["bands"],
        min_at_most=inner,
        inner_from=upper["bands"],
        span_at_least=max(0.0, outer - inner),
        resolved=sum(sum(r["zero_outside"]) for r in rows),
        unit_inside=sum(sum(r["unit_inside"]) for r in rows),
        total=2 * len(rows),
    )


def score(info, z, check=False):
    _, _, _, _, power, _, nu, meta = project.predictors(info, check)
    if z.shape != (meta["pairs"], BANDS) or not np.isfinite(z).all():
        raise ValueError("invalid observations")
    rows = [compare(i, j, power, nu, z) for i, j in combinations(range(BANDS), 2)]
    return dict(
        full=envelope(rows),
        long=envelope([r for r in rows if max(r["bands"]) <= 4]),
        tests=rows,
    )


def history(panel):
    target = HERE / "observed"
    meta = json.loads((target / (panel + ".json")).read_bytes())
    if panel == "phase":
        root = run.HERE / "phase"
        info = run.receive(meta["key"], 0, root)[0]
    else:
        root = window.VIEW
        info = window.read()[0]
    if (
        meta["manifest"] != run.booking.digest(root / "manifest.json")
        or meta["plan"] != run.booking.digest(HERE / "PLAN.md")
        or meta["key"] != project.KEYS[panel]
        or meta["file"] != run.booking.digest(target / (panel + ".npz"))
        or meta["seals"]
        != json.loads((root / "manifest.json").read_bytes())["cases"][meta["key"]][
            "seals"
        ]
    ):
        raise ValueError("archive binding")
    with np.load(target / (panel + ".npz")) as d:
        x, y = d["home0"], d["home1279"]
    if abs(x - y).max() > PAD:
        raise ValueError("receivers disagree")
    result = score(info, x)
    second = score(info, y, True)
    errors = []
    for a, b in zip(result["tests"], second["tests"], strict=True):
        for k in ("gains", "se"):
            errors.append(max(abs(np.array(a[k]) - b[k])))
        for k in ("zero_outside", "unit_inside", "max_at_least", "min_at_most"):
            if a.get(k) != b.get(k):
                raise ValueError(("different decisions", a, b))
    if max(errors) > PAD:
        raise ValueError("unstable gain")
    return dict(
        key=meta["key"],
        observed=run.booking.digest(target / (panel + ".json")),
        max_error=float(max(errors)),
        **result,
    )


if __name__ == "__main__":
    print(json.dumps({k: history(k) for k in project.KEYS}, indent=1, allow_nan=False))
