"""Numerical brackets for the continuum contact integral and finite checks."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from .. import continuum
from . import bands


def integral(pattern, degree):
    """Polynomial lower and upper integrands, exactly averaged in real arithmetic."""
    size = 4*degree
    axis = 2*np.pi*(np.arange(size)+.5)/size
    y, z = np.meshgrid(axis, axis, indexing="ij")
    points = np.column_stack((np.zeros(y.size), y.ravel(), z.ravel()))
    unit = pattern.rate.min()
    coeff = pattern.rate/unit
    if not np.allclose(coeff, pattern.paths, rtol=0, atol=1e-12) or coeff.sum() != 24:
        raise ValueError("Check the measured stencil")
    total = np.zeros(2)
    for x in axis:
        points[:, 0] = x
        angles = points @ pattern.directions.T
        r = np.sin(angles/2)**2 @ coeff
        v = (np.sin(angles) @ (coeff[:, None]*pattern.steps))/2
        square = r*r+(v*v).sum(axis=1)
        sine = np.sqrt(square)/24
        q = (np.sin(degree*np.arcsin(sine))/(degree*sine))**4
        total += [np.sum((1-q)*r/square), np.sum(q)]
    low, slack = total/size**3/unit
    return np.array([low, low+3*slack])


def run(degree=32):
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    fit = continuum.calibration()["fit"]
    m = 3*fit["chi"]
    speed = pattern.moment/2
    x = integral(pattern, degree)
    rest = m/np.hypot(1., m*x[::-1])
    targets = np.vstack((np.zeros(3), continuum.BEARINGS))
    limit = np.hypot(rest, speed*np.linalg.norm(targets, axis=1)[:, None])
    series = {}
    for flat in (False, True):
        table = {}
        for L in (1, 2, 4, 8, 16, 32, 48):
            samples = [bands.read(pattern, L, k, m, flat) for k in targets]
            table[L] = dict(energies=[s["positive"]["energy"] for s in samples],
                            rest=samples[0], mixed=samples[-1])
        series["flat" if flat else "matching"] = table
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=data.homes, degree=degree, pitch=targets, contact=m, speed=speed,
                integral=x, limit=limit, series=series)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
