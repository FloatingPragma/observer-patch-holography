"""Logarithmic depth implications of the existing radial ratio intervals."""

from fractions import Fraction
import json
from math import ulp

import numpy as np

from ...chime import sphere
from .. import run, window
from . import project

HERE = project.HERE
MARGIN = 1e-6
POWER_FLOOR = 1e-12
# Gamma bounds, then the selected high/low bands forcing some depth
# above a test value, and the test value below which some depth must lie
# (always using bands 5 and 6). Values in thousandths, chosen after inspection.
CHECKS = {
    "phase": [
        (0, 1, 2, 5, 70, 111),
        (0.75, 1.25, 2, 5, 70, 105),
        (1, 2, 2, 5, 55, 109),
    ],
    "confirm": [
        (0, 1, 1, 4, 135, 102),
        (0.75, 1.25, 1, 4, 138, 96),
        (1, 2, 1, 5, 105, 100),
    ],
}


def envelope(nu, gamma, depth):
    """Low response at gamma minimum. High response at gamma maximum."""
    lam = nu * (nu + 1)
    k = (np.sqrt(gamma**2 + 4 * lam) - gamma) / 2
    return (lam / k) * np.exp(-k * depth)


def recheck_weights(c, power, group, first, last):
    """Reproject a cancellation in both cuts exactly on the same binary inputs."""
    if not np.isfinite(c).all() or not np.isfinite(power).all() or (power < 0).any():
        raise ArithmeticError("invalid modal coefficient")
    # Bound all corrections together by one spacing at the smallest allowed
    # denominator. This also bounds the change for any subset of the modes.
    remaining = Fraction(ulp(POWER_FLOOR))
    for i, k in np.argwhere((c < 0).any(axis=0)):
        mask = group == k
        if mask.sum() < 2:
            raise ArithmeticError("unexpected singleton weight")
        a = list(map(Fraction, first[i, mask]))
        b = list(map(Fraction, last[i, mask]))
        s = [x + y for x, y in zip(a, b, strict=True)]
        d = [x - y for x, y in zip(a, b, strict=True)]

        def dot(x, y):
            return sum(u * v for u, v in zip(x, y, strict=True))

        norm = dot(s, s)
        scale = dot(d, s) / norm if norm else 0
        r = [x - scale * y for x, y in zip(d, s, strict=True)]
        exact = dot(r, r)
        if not 2 * dot(r, a) == -2 * dot(r, b) == exact:
            raise ArithmeticError("inconsistent signed weights")
        value = float(exact)
        for old in (*c[:, i, k], power[i, k]):
            remaining -= abs(Fraction(old) - exact)
        remaining -= 2 * abs(Fraction(value) - exact)
        if remaining < 0 or (exact and not value):
            raise ArithmeticError("unresolved modal coefficient")
        c[:, i, k] = value
    return c


def coefficients(info, check):
    v, val, _, r, power, group, nu, meta = project.predictors(info, check)
    words = sphere._codes(info)
    load = words[:, 2 : 3 * meta["cuts"] : 3].T // 3 % 3
    x = ((load.astype(float) - info["initial_loads"]) @ v) / np.sqrt(val)
    m = len(r)
    starts = np.r_[0, np.flatnonzero(np.diff(group)) + 1]
    # In exact arithmetic each equals power. Check the signed weights
    # directly to allow arbitrarily different gains on the two cuts.
    c = np.stack(
        [np.add.reduceat(r * y, starts, axis=1) for y in (2 * x[:m], -2 * x[-m:])]
    )
    return nu, power, recheck_weights(c, power, group, x[:m], x[-m:])


def implication(inputs, row, a, b, depth, deeper):
    nu, power, c = inputs
    low, high = row["bands"]
    bands = np.searchsorted(project.CUTS, nu) + 1
    mask = [bands == k for k in (low, high)]
    norm = [power[:, k].sum(1) for k in mask]
    keep = (norm[0] > POWER_FLOOR) & (norm[1] > POWER_FLOOR)
    if keep.sum() != row["pairs"] or not nu[mask[0]].max() < nu[mask[1]].min():
        raise ValueError("mismatched bands")

    def bound(side, gamma):
        coef = c[:, keep, :][:, :, mask[side]]
        total = coef.sum(2)
        if (total <= 0).any():
            raise ArithmeticError("empty contributing cut")
        value = envelope(nu[mask[side]], gamma, depth)
        return (coef @ value) / norm[side][keep]

    if deeper:
        ratio = bound(1, a) / bound(0, b)
        index = int(ratio.argmin())
        target = row["ratio_max"]
        gap = float(ratio.min() - target)
    else:
        ratio = bound(1, b) / bound(0, a)
        index = int(ratio.argmax())
        target = row["ratio_min"]
        gap = float(target - ratio.max())
    if not gap > MARGIN:
        raise ArithmeticError("insufficient separation")
    side, t = np.unravel_index(index, ratio.shape)
    cut = 1 + int(np.flatnonzero(keep)[t])
    return dict(
        depth=depth,
        bands=row["bands"],
        measured=target,
        envelope=float(ratio.flat[index]),
        gap=gap,
        pair=cut,
        second=bool(side),
    )


def study(inputs, tests, spec):
    rows = {tuple(r["bands"]): r for r in tests}
    out = []
    for a, b, lband, hband, far, near in spec:
        deep = implication(inputs, rows[lband, hband], a, b, far / 1000, True)
        shallow = implication(inputs, rows[5, 6], a, b, near / 1000, False)
        out.append(
            dict(
                gamma=[a, b],
                some_deeper=deep,
                some_shallower=shallow,
                spread=max(0, far - near) / 1000,
            )
        )
    return out


def report():
    path = HERE / "limits.json"
    panel = json.loads(path.read_bytes())
    cases = {}
    for label, key in project.KEYS.items():
        meta = HERE / "observed" / (label + ".json")
        root = run.HERE / "phase" if label == "phase" else window.VIEW
        if (
            panel[label]["key"] != key
            or panel[label]["observed"] != run.booking.digest(meta)
            or json.loads(meta.read_bytes())["manifest"]
            != run.booking.digest(root / "manifest.json")
        ):
            raise ValueError("wrong archive")
        info = run.receive(key, 0, root)[0] if label == "phase" else window.read()[0]
        results = [
            study(coefficients(info, check), panel[label]["tests"], CHECKS[label])
            for check in (False, True)
        ]
        error = max(
            abs(x[side]["envelope"] - y[side]["envelope"])
            for x, y in zip(*results, strict=True)
            for side in ("some_deeper", "some_shallower")
        )
        if error > 1e-7:
            raise ArithmeticError("different envelope")
        cases[key] = dict(error=error, bounds=results[0])
    return dict(limits=run.booking.digest(path), margin=MARGIN, cases=cases)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
