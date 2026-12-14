"""One addressed calibration pulse, first-contact work and future pair readings."""

from hashlib import sha256
import json
from math import cos, exp, pi
from pathlib import Path

import numpy as np

from . import junction as j
from . import junction_marker as marker
from . import patch_charge
from .first_replies import sign_basis
from .live_source import repeat_effect
from ..consensus.volume_response import settings
from ..row_27.port_pulse import ANG, exposure

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
TICKETS = [2098, 1563, 1094, 0, 1714, 948, 1088]


def reference():
    s = patch_charge.prepare()[0]
    p = 1 / (1 + 2 * exp(s))
    return s, p, (1 - 3 * p) * (1 - cos(ANG)) / 3


def trial(address, angle):
    """Propagate all twelve common-ray inputs in the full three-colour tensor product."""
    _, p, _ = reference()
    pulse = exposure(angle)
    rays = [np.linalg.eigh(v)[1][:, -1] for v in settings()]
    vectors = []
    for ray in rays:
        v = np.array(1)
        for h in range(6):
            v = np.kron(v, pulse @ ray if h in address else ray)
        vectors.append(v.reshape((3,) * 6))
    states = np.stack(vectors)
    # The independent uniform part stays proportional to the identity.
    hist, repeats = [], []
    basis = sign_basis()
    meter = repeat_effect(False)
    for a, b in (j.EDGES * 2)[:7]:
        pair = np.moveaxis(states, (1 + a, 1 + b), (0, 1)).reshape(9, -1)
        r = (1 - 3 * p) * (pair @ pair.conj().T) / 12 + np.eye(9) * p / 3
        hist.append(np.diag(basis @ r @ basis.T).real)
        repeats.append(np.vdot(meter, r).real)
        states = (states + 1j * states.swapaxes(1 + a, 1 + b)) / (1 + 1j)
    return np.array(hist), np.array(repeats)


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def read():
    s, p, a = reference()
    pilot = json.loads(marker.OUT.read_bytes())
    chart = j.chart()
    assert chart == pilot["chart"]
    base, _ = trial([], 0)
    common, _ = trial(range(6), ANG)
    np.testing.assert_allclose(common, base, atol=1e-13, rtol=0)
    trials = [trial([h], angle) for angle in (ANG, -ANG) for h in range(6)]
    hist = np.stack([t[0] for t in trials]).reshape(2, 6, 7, 9)
    repeats = np.stack([t[1] for t in trials]).reshape(2, 6, 7)
    odd = hist[..., 6:].sum(axis=-1)
    np.testing.assert_allclose(odd, 3 - 4 * repeats, atol=1e-13, rtol=0)
    first = [next(k for k, e in enumerate(j.EDGES) if h in e) for h in range(6)]
    cost = (odd[:, range(6), first] - p) * pi / 2
    pooled = 3 - 4 * np.average(repeats, axis=2, weights=TICKETS)
    forecast = [
        a * pilot["cases"][str(owner)]["price"] / pilot["unit"] for owner in j.HOLDERS
    ]
    delta = 5 * (pooled - p)
    assert np.max(abs(delta - forecast)) < 2e-12
    combined = hist.mean(axis=1)
    change = combined - base
    slope = -(change * np.log(base)).sum(axis=-1)
    finite = -(combined * np.log(combined) - base * np.log(base)).sum(axis=-1)
    assert np.max(abs(6 * slope - 4 * s * cost.mean() / pi)) < 1e-13
    return dict(
        chart=chart,
        marker_sha256=sha256(marker.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        signs=[1, -1],
        counts=[1, 1, 2, 2, 3, 4, 4],
        settings=TICKETS,
        idle=pack(base[0]),
        uniform_site=pack(combined[:, 0]),
        repeat=pack(repeats),
        first_work=pack(cost),
        pooled_odd=pack(pooled),
        delta_per_sweep=pack(delta),
        entropy_slope=pack(slope),
        finite_entropy_change=pack(finite),
        rest_energy=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
