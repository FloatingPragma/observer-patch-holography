"""Retarded scalar exposures at fixed pairs of planar apertures.

The source sees individual aperture offsets. No depth, material ruler,
volume kernel, electric increments or three-dimensional position enters.
"""

from functools import cache
from math import isqrt

import numpy as np

from . import destinations as dest

MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
REFS = (0, 2388, 1631, 977, 5385)
TICKS = 4096
DIGITS = 10**12
OFFSETS = (-4, 4, 16, 32)  # sixteenths of a squared delay


def prepare():
    source, data, receipt = dest.read()
    assert source["manifest_sha256"] == MANIFEST
    stops = np.repeat(np.arange(len(receipt["sizes"])), receipt["sizes"])
    ids = np.flatnonzero(stops % 2 == 0)
    sight = np.array([receipt["reports"][i][1] for i in ids])
    indices = np.searchsorted(data["names"], sight)
    assert np.array_equal(data["names"][indices], sight)
    arms = data["ab"][indices].astype(int)
    assert (arms.sum(-1)[:, 0] == arms.sum(-1)[:, 1]).all()
    assert (arms[:, 0, 0] != arms[:, 1, 0]).all()
    # Register the two sightings in transverse order within each pair.
    arms = np.take_along_axis(arms, arms[:, :, 0].argsort(axis=1)[:, :, None], axis=1)
    targets = arms[np.searchsorted(ids, REFS)]
    assert np.array_equal(ids[np.searchsorted(ids, REFS)], REFS)
    tags = {key: source[key] for key in ("run", "seed", "release", "manifest_sha256")}
    tags.update(
        bookings_sha256=dest.PIN,
        planar_sha256=source["patch"]["array_sha256"]["ab"],
        observers=[1597151118, 1597151106],
        domain="Calculated retarded means on the regular scalar continuation at the booked sightings. No archive field pulses.",
        ids=ids.tolist(),
        refs=REFS,
        ticks=TICKS,
        digits=DIGITS,
        offsets=OFFSETS,
    )
    return tags, arms, targets


def planar(change):
    # The individual triangular chart has two unit axes at 60 degrees.
    x, y = np.moveaxis(change, -1, 0)
    return x * x + x * y + y * y


def integrate(radial, stop):
    # Integral from 0 to stop of t times the normalized 2+1 response.
    return np.sqrt(np.maximum(stop * stop - radial, 0))


def pilots(arms, targets):
    r = planar(arms[:, None] - targets[None, :4])
    # Unequal positive gains fixed across the two exposures of one arm.
    # Dyadic values keep the reciprocal readout independent of gain.
    g = (4 + np.arange(r.size).reshape(r.shape) % 5) / 4
    return np.rint(
        DIGITS * g[..., None] * integrate(r[..., None], np.array([24, 32]))
    ).astype(np.int64)


def gate(a, b, m, ticks=TICKS):
    """Count products of two positive bin masses with BOTH bins inside.

    The bound on j at a fixed i comes from the requested gate alone.
    End the sum when no more bins of the second receiver contribute.
    """
    if m <= 0:
        return 0.0
    assert ticks % 4 == 0
    limit = m * (ticks // 4) ** 2
    last = isqrt(max(0, limit - b * ticks**2))
    first = isqrt(a * ticks**2)
    if last <= first:
        return 0.0
    edges = np.arange(first, last + 1, dtype=np.int64)
    change = np.diff(integrate(a, edges / ticks))
    available = limit - edges[1:] ** 2
    j = np.sqrt(available).astype(np.int64)
    assert (j * j <= available).all() and ((j + 1) ** 2 > available).all()
    return float(np.sum(change * integrate(b, j / ticks)))


@cache
def packet(a, b, m):
    return [round(gate(a, b, m + delta) * DIGITS) for delta in OFFSETS]


def spare(arms, targets, requests):
    # Separate local launches with the exchange of one pair as control.
    direct = planar(arms - targets[-1])
    crossed = planar(arms - targets[-1, ::-1])
    replies = []
    for (a, b), (c, d), m in zip(direct, crossed, requests, strict=True):
        replies.append(
            [
                isqrt(int(a) * TICKS**2) + 1,
                isqrt(int(b) * TICKS**2) + 1,
                *packet(int(a), int(b), int(m)),
                round(gate(int(c), int(d), int(m) + 32) * DIGITS),
            ]
        )
    return replies
