"""Convolve a resolved spherical ordinary source with fresh or persistent Poisson emitters."""

from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

from .. import astronomy as prior


class Shells:
    """Every shell has dm proportional to t**power dt and its measured total mass."""

    def __init__(self, edges, masses, power, centre=0.0):
        self.edges = np.asarray(edges, float)
        masses = np.asarray(masses, float)
        self.power = power
        self.centre = centre
        assert (
            self.edges[0] == 0
            and np.all(np.diff(self.edges) > 0)
            and np.all(masses >= 0)
        )
        norm = np.diff(self.edges ** (power + 1)) / (power + 1)
        self.amplitude = masses / norm
        self.primitive = []
        for k in (-1, 0, 1):
            n = power + k + 1
            self.primitive.append(
                np.r_[0.0, np.cumsum(self.amplitude * np.diff(self.edges**n) / n)]
            )
        self.total = self.primitive[1][-1] + centre

    def moments(self, end, k):
        n = self.power + k + 1
        t = np.clip(end, 0, self.edges[-1])
        i = np.minimum(
            np.searchsorted(self.edges, t, side="right") - 1, len(self.amplitude) - 1
        )
        return (
            self.primitive[k + 1][i]
            + self.amplitude[i] * (t**n - self.edges[i] ** n) / n
        )

    def nearby(self, r, d, include_centre=True):
        """Measured source mass in the ball of radius d centred at distance r."""
        r = np.asarray(r)[:, None]
        d = np.asarray(d)[None, :]
        assert r.min() > 0
        lo = abs(r - d)
        hi = r + d
        cap = [self.moments(hi, k) - self.moments(lo, k) for k in (-1, 0, 1)]
        enclosed = (
            self.moments(np.maximum(0, d - r), 0)
            + (d * d - r * r) * cap[0] / (4 * r)
            + cap[1] / 2
            - cap[2] / (4 * r)
        )
        point = self.centre if include_centre else 0.0
        enclosed += point * (d >= r)
        # Outside either nonoverlapping ball the exact cap is zero.
        enclosed = np.where(r - d >= self.edges[-1], 0.0, enclosed)
        total = self.primitive[1][-1] + point
        enclosed = np.where(d - r >= self.edges[-1], total, enclosed)
        return np.clip(enclosed, 0.0, total)


@lru_cache(maxsize=None)
def returns(L):
    """Exact first-return law by killed transitions, with the unreturned probability retained."""
    remaining = np.zeros(L)
    remaining[0] = 1
    out = []
    for _ in range(40000):
        remaining = (np.roll(remaining, 1) + 2 * remaining + np.roll(remaining, -1)) / 4
        out.append(remaining[0])
        remaining[0] = 0
        if remaining.sum() < 1e-17:
            break
    else:
        raise ArithmeticError("Clock survival exceeded the registered tail")
    t = np.arange(1, len(out) + 1)
    p = np.array(out)
    assert abs(t @ p - L) < 1e-11 and abs((t * t) @ p - L * (2 * L * L + 1) / 3) < 1e-8
    return t, p


@lru_cache(maxsize=None)
def clock_bins(L, tolerance):
    t, p = returns(L)
    lo = []
    hi = []
    avg = []
    weight = []
    i = 0
    while i < len(t):
        n = max(1, int(tolerance * t[i]))
        j = min(i + n, len(t))
        w = p[i:j].sum()
        lo.append(t[i])
        hi.append(t[j - 1])
        avg.append((t[i:j] @ p[i:j]) / w)
        weight.append(w)
        i = j
    return np.array(lo), np.array(hi), np.array(avg), np.array(weight)


def radial_grid(shells, targets, a, order, max_step):
    limits = np.asarray(targets)
    knots = np.unique(
        np.clip(
            np.r_[
                0,
                limits,
                shells.edges - a,
                shells.edges,
                shells.edges + a,
                np.arange(0, max(limits), max_step),
            ],
            0,
            max(limits),
        )
    )
    x, w = leggauss(order)
    r = (knots[1:, None] + knots[:-1, None] + np.diff(knots)[:, None] * x) / 2
    v = 2 * np.pi * np.diff(knots)[:, None] * w * r * r
    return r, v, knots


def renewal_exponent(a, t, s):
    """Poisson no-receipt exponent per emitter, including independently supplied replacements."""
    u = 1 - s + s * a
    return (a * (1 - s) / u) * t + (s * a * a / u**2) * (
        -np.expm1(t * (np.log(s) + np.log1p(-a)))
    )


class VisitProfile:
    """The same radial mass input on both clocks. All kinematics enter after this map."""

    def __init__(
        self,
        shells,
        targets,
        *,
        a=0.8,
        L=23,
        step=0.04,
        clock_step=0.1,
        order=4,
        radial_step=3,
    ):
        self.r, self.volume, self.knots = radial_grid(
            shells, targets, a, order, radial_step
        )
        self.index = np.searchsorted(self.knots, targets) - 1
        lo_t, hi_t, mean_t, self.weight = clock_bins(L, clock_step)
        self.L = L
        self.total = shells.total
        reach = max(targets) + shells.edges[-1] + a
        n = max(1, int(np.ceil(np.log(reach / a) / step)))
        d = np.geomspace(a, reach, n + 1)
        lo = 0.25 * (a / d[1:]) ** 4
        hi = 0.25 * (a / d[:-1]) ** 4
        mid = np.sqrt(lo * hi)

        def first(h, t):
            return -np.expm1(np.log1p(-h[:, None]) * t[None, :])

        rates = [np.r_[0.25, z] for z in (lo, mid, hi)]
        survival = [
            first(h, t) for h, t in zip(rates, (lo_t, mean_t, hi_t), strict=True)
        ]
        retained = [
            renewal_exponent(h[:, None], t[None, :], 0.75)
            for h, t in zip(rates, (lo_t, mean_t, hi_t), strict=True)
        ]
        self.fresh = [np.empty(self.r.size) for _ in rates]
        self.fixed = [np.empty((self.r.size, len(self.weight))) for _ in rates]
        self.renewed = [np.empty_like(x) for x in self.fixed]
        for i in range(0, self.r.size, 96):
            part = slice(i, i + 96)
            radii = self.r.ravel()[part]
            nearby = shells.nearby(radii, d, include_centre=False)
            diff = np.diff(nearby, axis=1, prepend=0.0)
            assert diff.min() > -2e-9 * shells.total
            dm = np.maximum(diff, 0.0)
            point = 0.25 * np.minimum(1.0, a / radii) ** 4
            for i, (h, k, e, t) in enumerate(
                zip(rates, survival, retained, (lo_t, mean_t, hi_t), strict=True)
            ):
                self.fresh[i][part] = dm @ h
                self.fixed[i][part] = dm @ k
                self.renewed[i][part] = dm @ e
                if shells.centre:
                    self.fresh[i][part] += shells.centre * point
                    self.fixed[i][part] += shells.centre * first(point, t)
                    self.renewed[i][part] += shells.centre * renewal_exponent(
                        point[:, None], t[None, :], 0.75
                    )

    def mass(self, m0, history, index=1):
        if m0 == "saturated":
            y = np.ones(self.r.size)
        elif m0 == "dilute":
            if history == "fresh":
                y = self.L * self.fresh[index]
            elif history in ("fixed", "renewed"):
                field = self.fixed if history == "fixed" else self.renewed
                y = field[index] @ self.weight
            else:
                raise ValueError(history)
        elif history == "fresh":
            y = prior.response(self.fresh[index] / m0, self.L)
        elif history in ("fixed", "renewed"):
            field = self.fixed if history == "fixed" else self.renewed
            y = (-np.expm1(-field[index] / m0)) @ self.weight
        else:
            raise ValueError(history)
        return np.cumsum((self.volume * y.reshape(self.r.shape)).sum(axis=1))[
            self.index
        ]


def cgm_shells(row, factor=0, parts=160):
    """The reported hot mass and beta slope, truncated at the adopted virial radius."""
    z = row["redshift"]
    m = row["mean_virial_mass_msun"]
    star = row["median_stellar_mass_msun"]
    om = 0.3089
    E = om * (1 + z) ** 3 + 1 - om
    x = om * (1 + z) ** 3 / E - 1
    delta = 18 * np.pi**2 + 82 * x - 39 * x * x
    rvir = (2 * prior.G * m / (delta * (0.06774**2) * E)) ** (1 / 3)
    f, err = row["stars_plus_hot_fraction"]
    gas = max(0.0, m * (f + factor * err) - star)
    core = row["core_kpc"][0]
    beta = row["beta"][0]
    edges = np.r_[0, np.geomspace(0.1, rvir, parts)]
    shape = [
        quad(lambda r: r * r * (1 + (r / core) ** 2) ** (-1.5 * beta), low, h)[0]
        for low, h in zip(edges[:-1], edges[1:], strict=True)
    ]
    return Shells(edges, gas * np.array(shape) / sum(shape), 2, star), rvir, gas
