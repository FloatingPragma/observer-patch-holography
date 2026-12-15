"""Calibrations, controls, work per transfer and held-out comparisons."""

import json

import numpy as np

from . import (axis, baseline, certificate, contact, exchange, impulse, occupied, partner,
               pulse, ramp, receiver, supply)


def replay():
    paid = supply.sample()
    lower = paid["rows"][0]
    x, _ = supply.experiment(lower["range"], lower["count"])
    v, _ = impulse.cool()
    free = impulse.sample()
    bound = certificate.check()
    return dict(charts=axis.read(), return_test=[axis.return_test(h, 5) for h in axis.fixed()],
                laws=contact.compare(), supply=paid, empty=free, sites=receiver.compare(free),
                donor=exchange.donors(), idle=exchange.donors(True),
                overlap=float(abs(np.vdot(x, v))**2), joint=exchange.compare(x, v),
                ramp=ramp.run(), short=ramp.run(32), cycle=ramp.cycle(),
                bound=[bound.numerator, bound.denominator],
                filled=occupied.sample(lower), partner=partner.sample(lower),
                booked=baseline.table(), unsorted=baseline.table(False), pulse=pulse.sample())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
