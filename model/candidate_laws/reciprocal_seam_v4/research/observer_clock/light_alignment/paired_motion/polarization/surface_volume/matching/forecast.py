"""Forecast two charge returns without a charged array diagonalization."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from .. import continuum
from ..frames import contact_check, meter
from . import bands

SIZE = 4
PITCHES = {"rest": np.zeros(3), "mixed": continuum.BEARINGS[-1]}
ROUND = 2e-8


def forecast(pattern, pitch, interval):
    n = SIZE**3
    estimate = np.mean(interval)
    uncertainty = n*np.ptp(interval)/2
    data = bands.read(pattern, SIZE, pitch, estimate)
    line = data["positive"]
    gap = min(line["energy"], -data["negative"]["energy"])
    if gap <= uncertainty:
        raise ValueError("Unresolved charge gap")
    stop = continuum.STOP
    centre = line["weight"]*np.exp(-1j*stop*line["energy"])
    # Full-layer perturbation bounds include the empty-band projector.
    calibration = uncertainty*(stop+1/(2*(gap-uncertainty)))
    width = data["tail"]+calibration+2*np.sqrt(2)*meter.PAD+ROUND
    return dict(centre=np.column_stack((centre.real, centre.imag)), radius=width,
                contact_error=calibration, bands=data)


def run():
    data = survey.recover()
    records = contact_check.run()
    homes = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        price = records["homes"][home]["predicted"]["delay"]
        homes[home] = dict(price=price, prediction={
            name: forecast(pattern, pitch, price) for name, pitch in PITCHES.items()})
    return dict(manifest=records["manifest"], extract=records["extract"],
                contacts=records["contacts"], shots=meter.TRIALS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
