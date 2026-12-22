"""Stored work above an axisymmetric ordinary disk, in the previously calibrated length units."""

from functools import lru_cache

import numpy as np

from ..spatial_transfer import clock_bins, renewal_exponent
from ...astronomy import response


def radial_axis(end, step, ratio, fixed=()):
    """Resolve the centre linearly and keep a maximum relative spacing farther out."""
    cross = step / ratio
    each = np.arange(0, min(cross, end), step)
    far = np.array([end])
    if end > cross:
        size = max(1, int(np.ceil(np.log(end / cross) / np.log1p(ratio))))
        far = np.geomspace(cross, end, size + 1)
    return np.unique(np.clip(np.r_[0, each, far, fixed], 0, end))


def overlap(centres, radius, edges):
    """Area common to a sampling circle and each uniform disk bounded by an input edge."""
    d, b, u = np.broadcast_arrays(centres[:, None, None], radius[None, :, None], edges)
    area = np.zeros(d.shape)
    inside = d <= abs(u - b)
    area[inside] = np.pi * np.minimum(u[inside], b[inside]) ** 2
    part = (~inside) & (d < u + b)
    d, u, b = d[part], u[part], b[part]
    height = np.sqrt(
        np.maximum(0, (u + b + d) * (u + b - d) * (d + u - b) * (d + b - u))
    )
    x = np.arctan2(height, d * d + u * u - b * b)
    y = np.arctan2(height, d * d + b * b - u * u)
    area[part] = u * u * (x - np.sin(2 * x) / 2) + b * b * (y - np.sin(2 * y) / 2)
    return area


def annuli(row, radii, distances):
    """Ring mass in each horizontal distance bin around each receiver."""
    e = np.asarray(row["edges"][1:])
    surface = np.asarray(row["surface_msun_pc2"]) * 1e6
    # Difference of nested uniform disks gives piecewise constant surface density.
    jumps = surface - np.r_[surface[1:], 0.0]
    total = np.pi * np.diff(np.r_[0.0, e] ** 2) @ surface
    if total == 0:
        return np.zeros((len(radii), len(distances) - 1)), 0.0
    values = []
    for i in range(0, len(radii), 12):
        d = radii[i : i + 12]
        area = overlap(d, distances[1:], e)
        mass = area @ jumps
        dm = np.diff(mass, axis=1, prepend=0.0)
        assert np.min(dm) >= -2e-9 * total
        assert np.max(abs(mass[:, -1] - total)) <= 1e-10 * total
        dm = np.maximum(dm, 0)
        values.append(dm * (total / dm.sum(axis=1))[:, None])
    return np.concatenate(values), total


@lru_cache(maxsize=20)
def bins(step):
    return clock_bins(23, step)


class DiskField:
    def __init__(self, row, *, grid_step, rel_step, bin_step, clock_step, extent):
        self.row = row
        self.extent = extent
        self.radius = radial_axis(extent, grid_step, rel_step, row["edges"])
        self.height = radial_axis(extent, grid_step / 2, rel_step)
        max_d = extent + row["edges"][-1]
        # Resolve the finite receiver and integrate complete annuli out to the last emitter.
        edges = radial_axis(max_d, 0.8 * bin_step, bin_step, [0.8])
        self.dm, self.mass = annuli(row, self.radius, edges)
        self.b2 = (edges[:-1] ** 2 + edges[1:] ** 2) / 2
        self.first = (
            0.25 * np.minimum(1.0, 0.8**2 / (self.b2[:, None] + self.height**2)) ** 2
        )
        self.clock = bins(clock_step)
        self.shape = (len(self.radius), len(self.height))
        self.cache = {}

    def exposures(self, history):
        if history in self.cache:
            return self.cache[history]
        h = self.first
        if history == "fresh":
            exp = self.dm @ h
        else:
            t = self.clock[2]
            # Bound memory by computing one group of heights at a time.
            exp = np.empty((*self.shape, len(t)))
            for n in range(0, len(self.height), 12):
                part = slice(n, n + 12)
                a = h[:, part, None]
                if history == "measured":
                    f = renewal_exponent(a, t, 0.75)
                elif history == "permanent":
                    f = -np.expm1(np.log1p(-a) * t)
                else:
                    raise ValueError(history)
                exp[:, part, :] = (self.dm @ f.reshape(len(self.b2), -1)).reshape(
                    len(self.radius), -1, len(t)
                )
        self.cache[history] = exp
        return exp

    def density(self, mass, history):
        exp = self.exposures(history)
        if mass == "saturated":
            return np.ones(self.shape)
        if history == "fresh":
            return 23 * exp if mass == "dilute" else response(exp / mass, 23)
        weights = self.clock[3]
        if mass == "dilute":
            return exp @ weights
        return -np.expm1(-exp / mass) @ weights


def interpolate_weights(radial, vertical, r, z):
    i = np.clip(np.searchsorted(radial, r, side="right") - 1, 0, len(radial) - 2)
    j = np.clip(np.searchsorted(vertical, z, side="right") - 1, 0, len(vertical) - 2)
    f = (r - radial[i]) / (radial[i + 1] - radial[i])
    g = (z - vertical[j]) / (vertical[j + 1] - vertical[j])
    assert (
        f.min() >= -1e-10 and g.min() >= -1e-10 and max(f.max(), g.max()) <= 1 + 1e-10
    )
    ix = i * len(vertical) + j
    return [
        (ix, (1 - f) * (1 - g)),
        (ix + 1, (1 - f) * g),
        (ix + len(vertical), f * (1 - g)),
        (ix + len(vertical) + 1, f * g),
    ]


def truncation(ordinary_mass, m0, rho, out, radius, source_edge, G):
    """Absolute omitted squared-speed bound from every source outside the integration sphere."""
    assert out > max(radius, source_edge)
    coeff = 23 * 0.25 * 0.8**4 * ordinary_mass / m0
    return (
        4
        * np.pi
        * G
        * radius
        * rho
        * coeff
        / (3 * out**3 * (1 - source_edge / out) ** 4 * (1 - radius / out) ** 2)
    )
