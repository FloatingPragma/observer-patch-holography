"""Two source comparisons on one finite rim. Only the apparatus knows the separation."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from . import single_stop as solo
from ..row_19 import sky_dipole as sky

OUT = Path(__file__).with_suffix(".json")
N = sky.N
T = 0.5
R = 1 / 32


@cache
def source(shift):
    """Independent E-side determination of the clock moment."""
    idx, g = solo.d.source(1 / 80, ((shift, 1),))
    stop = 360
    counts = solo.measure(solo.packet(idx, g, stop))
    return dict(shift=shift, E=float(solo.decode(counts, T)[1]), records=counts)


def read(shift, radius, m):
    """Isotropic direction integral of the stop score and first moment along centre-to-site."""
    blank, contrast = sky.signs(shift / N)
    radii = np.atleast_1d(radius)
    assert np.all(radii > 0)
    assert sky.EDGES[0] < m - max(radii) and sky.EDGES[-1] > m + max(radii)
    x = np.clip((m - sky.EDGES) / radii[:, None], -1, 1)
    score = sky.DATES * contrast
    return blank, -np.diff(x, axis=1) @ score / 2, -np.diff(x * x, axis=1) @ score / 4


def local(shift, radii):
    cal, scalar, _ = read(shift, radii, T)
    first, last = sky.EPOCHS
    gradient = (read(shift, radii, first)[2] - read(shift, radii, last)[2]) / (
        last - first
    )
    return cal, scalar, gradient


def decode(record):
    """The three means of raw signed products. No energies or hidden positions."""
    scale = 16 * N**4 / np.prod(record["blanks"]) ** 2
    return dict(
        overlap=float(record["R"] * scale * record["scalar"]),
        dipole=float(3 * scale * record["axis"]),
        cross_flux=float(-(record["R"] ** 2) * scale * record["slope_product"]),
    )


def rim(d, r, shift=0, order=48):
    # The apparatus sets the two delays. The teams retain their measured
    # stop labels and directions, with the z axis fixed by the equipment.
    z, w = np.polynomial.legendre.leggauss(order)
    w = w / 2
    t = np.sqrt(d * d + r * r - 2 * d * r * z)
    p, a, ga = local(0, np.array([r]))
    q, b, gb = local(shift, t)
    record = dict(
        R=r,
        blanks=[float(p), float(q)],
        scalar=float(a[0] * (w @ b)),
        axis=float(a[0] * ((w * z) @ b)),
        slope_product=float(ga[0] * ((w * ((r * z - d) / t)) @ gb)),
    )
    return dict(d=d, shift=shift, records=record, scores=decode(record))


def report():
    return dict(
        scope="Signed guide expectations in a supplied chart. The cross flux is a comparison of two label differences. No impulse is imposed or measured.",
        epochs=sky.EPOCHS,
        order=48,
        independent_sources=[source(shift) for shift in (0, 6)],
        observations=[
            rim(d, r, s)
            for d, r, s in (
                (1 / 16, R, 0),
                (1 / 8, R, 0),
                (1 / 8, 3 / 64, 0),
                (1 / 8, R, 6),
                (-1 / 8, R, 6),
                (1 / 16, 3 / 32, 0),
            )
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
