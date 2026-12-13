"""What can two ordinary occupancy reports certify about the charged opening?"""

from math import isqrt, log, sqrt

import numpy as np

from ....research.free_records.box import cli
from ...row_15.mean_floor import UNIT, coefficients
from .. import planck
from . import guide, modes, weigh

TRIALS = 2**34
SEED = 49264927
# 2 x (20 occupancy returns plus two window questions). Include rounding.
RADIUS = sqrt(log(88/.01)/(2*TRIALS)) + 1e-9


def ceiling(yes):
    """Integer upper bound for UNIT times the magnitude of the return."""
    if type(yes) is not int or not 0 <= yes <= TRIALS:
        raise ValueError("Incomplete binary count")
    upper = min(TRIALS, yes + int(RADIUS*TRIALS) + 1)
    return min(UNIT, isqrt(UNIT**2 * upper // TRIALS) + 1)


def decode(returns, windows):
    base, moduli = coefficients()
    if len(returns) != len(moduli) or len(windows) != 2:
        raise ValueError("Need every delay and both charge windows")
    loss = sum(a*ceiling(p) for a, p in zip(moduli, returns, strict=True))
    lower = max(0, base*UNIT - 2*loss)/UNIT**2
    # The window question uses ten sweeps, each of five counts.
    bounds = [4*(UNIT-ceiling(p))/(30*UNIT) for p in windows]
    return dict(opening=lower, prepared=bounds,
                nominal_opening_ev=planck.ev(lower, modes.LENGTH),
                nominal_prepared_ev=[planck.ev(x, modes.LENGTH) for x in bounds])


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    assert len(chart["layers"]) == modes.LENGTH
    rng = np.random.default_rng(SEED)

    def yes(p):
        return int(rng.binomial(TRIALS, round(float(p), 10)))

    panels = []
    for field in (-1, 0):
        device = guide.Guide(chart["layers"], field)
        v = weigh.strict(field)
        rates = []
        a = guide.X
        for _ in range(20):
            device.advance(v)
            rates.append(float(abs(v[a, a+1])**2 + abs(v[a+1, a])**2))
        windows = []
        for launch in modes.candidates(field, np.pi):
            out = device.release(launch, 10)
            windows.append(float(np.sum(abs(out[guide.WINDOW, :])**2)))
        counts, hits = list(map(yes, rates)), list(map(yes, windows))
        panels.append(dict(field=field, both_occupied=rates, charge_in_window=windows,
                           returns=counts, windows=hits, lower=decode(counts, hits)))
    return dict(
        release=chart["release"], seed=chart["seed"], manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"], trials=TRIALS, sampling_seed=SEED,
        radius=RADIUS, source=guide.step.SITES[guide.X:guide.X+2],
        window=[guide.step.SITES[j] for j in guide.WINDOW],
        counts_per_sweep=modes.LENGTH, panels=panels, electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
