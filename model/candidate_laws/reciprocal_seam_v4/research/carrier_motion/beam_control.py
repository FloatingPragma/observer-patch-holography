"""Can the beam fool a curvature reader with the actual guide kept fixed?"""

import json
from math import pi

import numpy as np

from ...openwave.row_26 import null_beam as beam
from . import beam_patch as b
from . import six_cuts as c
from .registration import digest


def sensitivity(d, dd):
    """First variations of six-cut curvature and a spare prediction.

    The seventh and eighth settings are outside the six. No fit to the
    change of the spare reading enters the prediction.
    """
    block = d[np.ix_(c.SIX, c.SIX)]
    v = np.linalg.solve(block, np.ones(6))
    change = -2 * v @ dd[np.ix_(c.SIX, c.SIX)] @ v
    g = np.eye(8)[c.HOLD]
    g[:, c.SIX] = -np.linalg.solve(block, d[c.SIX][:, c.HOLD]).T
    r = g[0] @ d @ g[1]
    err = g[0] @ dd @ g[1]
    return {
        "blank_curvature": float(2 * v.sum()),
        "curvature_slope": float(change),
        "spare_residual": float(r),
        "residual_slope": float(err),
    }


def survey(x, gain, profiles, vac):
    # The beam study uses a 1/(4 pi^2) field normalization.
    factor = 4 * pi * pi * np.outer(x @ gain, x @ gain)
    w = factor * vac
    change = factor * ((profiles * beam.SIGN) @ profiles.T)
    i, j = np.triu_indices(8, 1)
    d = np.zeros((8, 8))
    d[i, j] = d[j, i] = 1 / w[i, j]
    return d, -(d**2) * change


def panel(x, gain, axis, path, n):
    f = np.array([beam.displacement(gain, axis, 2 * path.imag, n, y) for y in x])
    vacant = np.zeros((8, 8))
    for i, j in zip(*np.triu_indices(8, 1), strict=True):
        vacant[i, j] = vacant[j, i] = beam.vacuum(path, n, x[j] - x[i])[0]
    return survey(x, gain, f, vacant)


def limit(x, gain, axis):
    delta = x[:, None] - x
    sigma = ((delta @ np.diag([-1.0, 1.0, 1.0, 1.0])) * delta).sum(axis=-1)
    product = np.outer(x @ gain, x @ gain)
    z = delta @ gain - delta[:, :, 1:] @ axis
    return sigma / product, 2 * pi * pi * sigma**2 * z**2 / product


def make():
    raw = json.loads(b.FILES[2].read_bytes())
    assert raw["manifest_sha256"] == c.PIN
    gain = np.array(raw["gain_coefficients"])
    axis = np.array(raw["flat_frame"])[1, 1:]
    centre = np.array(raw["point"])
    path = beam.GUIDE.ordered(beam.GUIDE.tapes(beam.HORIZON))
    rows = []
    for scale in (1 / 2, 1 / 4, 1 / 8):
        x = centre + scale * (c.settings() - centre)
        d, dd = panel(x, gain, axis, path, 2048)
        rows.append(
            {
                "scale": scale,
                "guide": sensitivity(d, dd),
                "continuum": sensitivity(*limit(x, gain, axis)),
                "spare_chord_slope": float(dd[5, 6]),
            }
        )
    return {
        "scope": "Fixed guide commutator, unchanged cone and a smooth signed source comparison. Apparent curvature only.",
        "group": raw["group"],
        "manifest_sha256": c.PIN,
        "calibration_sha256": digest(b.FILES[2]),
        "sweeps": 2048,
        "rows": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
