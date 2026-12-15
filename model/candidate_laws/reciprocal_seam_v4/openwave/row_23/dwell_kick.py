"""Two local phases halfway through a charged flight, one terminal yes or no."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import phase_flight as flight

pd = flight.pd
OUT = Path(__file__).with_suffix(".json")
PHASES = (2 * np.pi / 7) * np.outer(np.arange(7), [0, 1, 3])


def cross(rates):
    """Extract the 01, 12, 02 coherences of the three routes, keeping all trials."""
    offsets = PHASES[:, [1, 2, 2]] - PHASES[:, [0, 1, 0]]
    return np.asarray(rates) @ np.exp(-1j * offsets) / 7


def sweep(s):
    a, b = (expm(-1j * s._generator(layer)) for layer in s.layers)
    return b @ a


def observe(u, words, x, anchor, tilts):
    sites = x + (1 if x == 4 else -1) * np.arange(3)
    launch = (words[:, x] == 1) & (words[:, anchor] == 5)
    assert launch.sum() == 1
    letters = words[:, sites] == 1
    half = u @ launch
    phases = np.vstack([PHASES, np.outer(tilts, np.arange(3))])
    # Holders outside the local phase gates are left alone. No path selection.
    pulse = 1 + letters @ (np.exp(1j * phases.T) - 1)
    final = u @ (half[:, None] * pulse)
    assert np.max(abs(np.sum(abs(final) ** 2, axis=0) - 1)) < 1e-12
    hit = np.sum(abs(final[letters[:, 2]]) ** 2, axis=0)
    return dict(
        start=x,
        lower=anchor,
        hits=hit[:7].round(13).tolist(),
        held=hit[7:].round(13).tolist(),
    )


def settings(x, anchor, bias, w):
    # Under the independent two-lower calibration w=36 times the price unit.
    unit = w / 36
    d = 1 if x == 4 else -1
    cancel = -2 * d * unit * (1 + 2 * bias + 6 * (anchor != 0))
    return np.array([cancel, cancel + 2 * np.pi / 3, cancel + np.pi])


def read():
    recoil = json.loads(pd.fp.OUT.read_bytes())
    w = float(pd.fp.contrast(*recoil["cases"][0]["rates"]["0125"][:2]))
    sector, words, _ = pd.guide(pd.k.c.waves.wiring(False), 1)
    shifted = Sector(
        sector.edges,
        dict(zip(sector.owners, sector.initial, strict=True)),
        np.array(sector.fluxes[0]) - 1,
    )
    assert shifted.words == sector.words
    assert np.all(np.array(shifted.fluxes) == np.array(sector.fluxes) - 1)

    def records(s, bias):
        u = sweep(s)
        return [
            observe(u, words, x, a, settings(x, a, bias, w))
            for x, a in ((4, 0), (4, 11), (7, 0), (7, 11), (4, 9))
        ]

    nominal = records(sector, 0)
    sector.electric *= 0
    return dict(
        manifest_sha256=pd.k.c.waves.step.PIN,
        preparation_sha256=sha256(flight.OUT.read_bytes()).hexdigest(),
        recoil_sha256=sha256(pd.fp.OUT.read_bytes()).hexdigest(),
        holders=list(pd.k.PATH),
        w=round(w, 13),
        nominal=nominal,
        shifted=records(shifted, -1),
        electric_off=records(sector, 0),
    )


if __name__ == "__main__":
    print(json.dumps(read(), allow_nan=False, indent=2))
