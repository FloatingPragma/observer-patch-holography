"""Predict the independent store comparison from the first crossing alone."""

import json

import numpy as np

from ..frames import contact_check, meter
from . import predict

# A separate neutral relay clock supplies the same known exchange for the pulse.
G = np.pi/64


def forecast(source, observed):
    m = np.mean(source)
    e = np.mean(observed)
    de = np.ptp(observed)/2
    dm = np.ptp(source)/2
    delta = e-m
    rate = np.hypot(G, delta/2)

    def transfer(t):
        p = (G*np.sin(t*rate)/rate)**2
        # Perturb just the relative diagonal, dropping a common phase.
        error = t*(de+dm)/2
        return dict(probability=p, contrast=-delta*p/G, pair=p*p,
                    probability_error=error+meter.PAD,
                    pair_error=2*error+meter.PAD,
                    contrast_error=(de+dm+abs(delta)*error)/G+2*meter.PAD)

    return dict(stop=transfer(32), undo=transfer(64))


def run():
    observed = predict.run()
    calibrations = contact_check.run()
    homes = {}
    for home, data in observed["homes"].items():
        source = calibrations["homes"][home]["predicted"]["delay"]
        inferred = data["fit"]["magnitude"]
        homes[home] = dict(source=source, crossing=inferred,
                           predicted=forecast(source, inferred))
    return dict(manifest=observed["manifest"], extract=observed["extract"],
                contacts=observed["contacts"], shots=meter.TRIALS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
