"""Retrospective test of radial cost variations on the same recorded releases."""

import json
from math import log, sqrt
import numpy as np
from scipy.special import roots_legendre

from . import archive, blind
from ..passage import read
from ..shell import depth, verify

LIMIT = log(200)
PAD = read.PAD
LEVELS = 13


def shapes(nu):
    # Coefficients of f in R=1+(f-reference)*slope after dipole calibration.
    return {
        "ordinary": (0.0, (nu - 1) / 2),
        "quadratic": (0.6, (10 / 3) * (nu - 1) / (2 * nu + 3)),
    }


def integrate(nu):
    """Numerical integration on the unit ball, normalized on the first mode."""
    x, dx = roots_legendre(160)
    r = (x + 1) / 2
    n = nu[:, None]
    degree = n * (n + 1)
    f = r**n / n
    gradient = r ** (n - 1)
    density = r**2 * gradient**2 + degree * f**2
    w = np.stack([1 - r, np.ones_like(r), 1 - r**2, (1 - r) ** 2, r * (1 - r)])
    ratio = degree * ((density * (dx / 2)) @ w.T)
    return ratio / ratio[0]


def coefficients(nu):
    basic, extra = shapes(nu).values()
    return np.column_stack(
        [
            1 + (c - zero) * slope
            for (zero, slope), c in [
                (basic, 0),
                (basic, 1),
                (extra, 0.75),
                (extra, 0),
                (extra, 1),
            ]
        ]
    )


class Fit:
    """A common meter/phase gain and one common fraction on every start in a panel."""

    def __init__(self, h, y, meters, shape):
        self.zero, slope = shapes(h.nu)[shape]
        self.a = h.weight.sum(1)[:, None]
        self.b = (h.weight @ slope)[:, None]
        y = np.array(y)[:, None]
        self.base = np.where(y > 0, h.base[:, None], 1 - h.base[:, None])
        self.fringe = y * h.interference[:, None]
        nominal = self.base + self.fringe.real
        if not np.isin(y, [-1, 1]).all() or np.min(nominal) <= PAD:
            raise ValueError("sign or probability")
        self.top = float(np.log(nominal - PAD).sum())
        g, se = np.array(meters).T
        self.precision = float(np.sum(se**-2))
        self.g = float(np.average(g, weights=se**-2))
        self.offset = self.precision * (1 - self.g) ** 2 / 2
        self.radius = sqrt(
            2 * (LIMIT + self.offset - self.top + len(y) * PAD + 1e-6) / self.precision
        )

    def bounds(self, f, g, df, dg):
        """Lower score on a rectangle and upper score along its fixed-gain midline."""
        h = self.a + (f - self.zero) * self.b
        z = self.fringe * np.exp(1j * (g * h - self.a))
        obs = self.base + z.real
        arc = np.abs(self.b * g) * df
        err = arc + (np.abs(h) + np.abs(self.b) * df) * dg
        hi = np.minimum(1, obs + abs(z) * np.minimum(2, err))
        lo = np.maximum(0, obs - abs(z) * np.minimum(2, arc))
        m = self.precision * abs(g - self.g) ** 2 / 2 - self.offset
        m_min = (
            self.precision * np.maximum(0, abs(g - self.g) - dg) ** 2 / 2 - self.offset
        )
        lower = self.top - np.log(hi + PAD).sum(0) + m_min - PAD
        witness = self.top - np.log(lo + PAD).sum(0) + m + PAD
        return lower, witness

    def project(self, value=None):
        """Keep aliases. Every fractional interval with a gain witness needs no refinement."""
        fixed = value is not None
        f = np.array([value if fixed else 0.5])
        g = np.array([self.g])
        df, dg = (0.0 if fixed else 0.5), self.radius
        count, inside, possible = 0, [], []
        for level in range(LEVELS + 1):
            count += len(f)
            lower, upper = np.hstack(
                [
                    np.stack(self.bounds(f[i : i + 256], g[i : i + 256], df, dg))
                    for i in range(0, len(f), 256)
                ]
            )
            if not (lower <= upper).all():
                raise ArithmeticError("invalid bound")
            have = np.unique(f[upper <= LIMIT])
            inside.extend(zip(have - df, have + df))
            pending = (lower <= LIMIT) & ~np.isin(f, have)
            if not pending.any():
                break
            f, g = f[pending], g[pending]
            if level == LEVELS:
                possible.extend((u - df, u + df) for u in np.unique(f))
                break
            df /= 2
            dg /= 2
            if fixed:
                f, g = np.r_[f, f], np.r_[g - dg, g + dg]
            else:
                f, g = (
                    np.r_[f - df, f - df, f + df, f + df],
                    np.r_[g - dg, g + dg, g - dg, g + dg],
                )
        return dict(
            inside=depth.merge(inside),
            possible=depth.merge(inside + possible),
            boxes=count,
        )


def panel(keys, frozen):
    frames = blind.basis(keys[0])
    grid = coefficients(frames[1][6])
    quadrature = integrate(frames[2][6])
    err = float(np.max(abs(grid - quadrature)))
    if err > 1e-9:
        raise ArithmeticError("inconsistent quadrature")
    pieces, signs, meters, checks = [], [], [], {}
    for key in keys:
        info, tape = archive.inputs(key)
        if frames[0] != (info["faces"], info["neighbors"]):
            raise ValueError("different angular calibration")
        rows = read.select(info, tape["lab"])
        h, se = depth.predict(info, tape, rows, frames[1])
        g = float(h.gain[0])
        meters.append((g, se))
        pieces.append(h)
        mat = verify.propagate(
            info, tape, rows, frames[2], g * quadrature.T[:, frames[2][3]] - 1
        )
        p = h.positive(g * h.weight @ grid)
        delta = float(abs(mat - p).max())
        slot = frozen[key]
        np.testing.assert_allclose(
            p[:, 0], [r["meter"] for r in slot["rows"]], atol=PAD, rtol=0
        )
        if delta > PAD:
            raise ArithmeticError("inconsistent links")
        answer = archive.answers(key)
        y = np.array([int(answer[r["t"] - 1, r["j"]]) for r in rows])
        signs.extend(y)
        obs = np.where(y[:, None] > 0, p, 1 - p)
        check = np.log((obs[:, 0:1] - PAD) / (obs[:, 1:] + PAD)).sum(0)
        checks[key] = dict(n=len(rows), direct_error=delta, logs=check.tolist())
    h = depth.Hand(
        *(
            np.concatenate([getattr(a, k) for a in pieces])
            for k in ("base", "interference", "weight", "gain")
        ),
        frames[1][6],
    )
    a = Fit(h, signs, meters, "ordinary")
    q = Fit(h, signs, meters, "quadratic")
    return dict(
        n=len(signs),
        quadrature_error=err,
        starts=checks,
        calibrated=np.sum([r["logs"] for r in checks.values()], axis=0).tolist(),
        gain=a.g,
        se=1 / sqrt(a.precision),
        outer_radius=a.radius,
        ordinary=a.project(),
        quadratic=q.project(),
        at_unit_gain=[
            float(t.bounds(np.array([u]), np.array([1.0]), 0.0, 0.0)[0][0])
            for t, u in ((a, 1), (q, 0.75), (q, 0), (q, 1))
        ],
        plain_possible=bool(a.project(1.0)["possible"]),
        diamond_possible=bool(q.project(0.75)["possible"]),
    )


def report():
    path = archive.HERE / "calibration.json"
    frozen = json.loads(path.read_bytes())
    if frozen["view"] != archive.digest(archive.ROOT / "hashes.json"):
        raise ValueError("changed archive")
    return dict(
        plan=archive.digest(archive.HERE / "ACTION_PLAN.md"),
        calibration=archive.digest(path),
        shape_order=["ordinary", "diamond", "squared", "product"],
        threshold=LIMIT,
        levels=LEVELS,
        panels={
            k: panel(list(p["starts"]), p["starts"])
            for k, p in frozen["panels"].items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
