"""Certify a low charge response in the presence of the registered cuts."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from .. import continuum
from ..matching import bands
from . import sites

SIZES = (1, 2, 3, 5, 9, 17, 33, 49)


def rest(pattern, L, price):
    """Recover the periodic low column including high-frequency corrections."""
    n = L**3
    band = bands.Reduction(bands.folded(pattern, L, np.zeros(3)), price)
    line = band.pair()["positive"]
    energy = line["energy"]
    h, _ = band.effective(energy)
    if np.linalg.norm(h[2:5]) > 1e-12:
        raise ValueError("Check cancellation of the vector at rest")
    a, b = np.linalg.eigh(np.array([[-h[-1], h[1]], [h[1], h[-1]]]))
    if abs(a[-1]+h[0]-energy) > 1e-12:
        raise ValueError("Check the resting spinor")
    rail = b[:, -1]*np.sign(b[1, -1])
    coefficients = np.zeros((n, 5))
    denom = n*n*band.square-energy**2
    coefficients[1:, 0] = -energy**2/denom
    coefficients[1:, 1:] = (-n*energy/denom[:, None])*band.fold[:, :4]
    delta = n*np.fft.ifft(coefficients, axis=0)
    if np.max(abs(delta[:, :2].imag))+np.max(abs(delta[:, 2:].real)) > 1e-11:
        raise ValueError("Unexpected parity of the neutral Green function")
    corr = np.column_stack((delta[:, :2].real, delta[:, 2:].imag))
    return dict(energy=energy, rail=rail, retained=line["retained"], correction=corr)


def errors(pattern, L, missed, state):
    """Upper bound valid for each tag and every reciprocal choice of sign flip."""
    n = L**3
    corr = state["correction"]
    bound = 0.
    for step, w, fraction in zip(pattern.directions, pattern.rate, missed, strict=True):
        j = (np.arange(n)+step @ bands.partner(L)) % n
        even = abs(corr[:, :2]-corr[j, :2]).sum(axis=1)
        odd = abs(corr[:, 2:])+abs(corr[j, 2:])
        bound += w*np.mean(fraction*(even**2+(odd**2).sum(axis=1)))
    return n*np.sqrt(state["retained"]*pattern.rate.sum()*bound/2)


def scan(pattern, routes, size, L, price):
    state = rest(pattern, L, price)
    missed, counts = sites.cuts(L, pattern.directions, routes, size, sites.origin(L))
    defect = errors(pattern, L, missed, state)
    return dict(**counts, energy=state["energy"], retained=state["retained"],
                rail=state["rail"], defect=defect)


def run():
    data = survey.recover()
    records = []
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        routes = sites.traffic(data, i == 0)
        records.append((pattern, routes))
    a, b = records
    if a[1] != b[1] or not np.array_equal(a[0].directions, b[0].directions):
        raise ValueError("The observers disagree on the registered cuts")
    np.testing.assert_array_equal(a[0].rate, b[0].rate)
    m = 3*continuum.calibration()["fit"]["chi"]
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=data.homes, reports=len(data.reports), directions=len(routes),
                prices=m, sizes={L: scan(*a, len(data.reports), L, m) for L in SIZES})


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
