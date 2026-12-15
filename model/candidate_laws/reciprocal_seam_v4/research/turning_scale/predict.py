"""Frozen comparison using only receiver readings and the commanded impulse."""

from math import cos, hypot, pi, sin, sqrt

from ..two_lane import counts, reader
from . import meter


def flight(wave, duration, price, exchange):
    u = [1-cos(pi*k/2) for k in wave]
    d = sqrt(2*(sum(u)+u[0]*u[1]+u[0]*u[2]+u[1]*u[2]))
    m = reader.midpoint(price)
    axial = d*reader.midpoint(exchange)/2
    energy = hypot(m, axial)
    if min(price) <= 0 or min(exchange) <= 0 or duration not in (1, 3):
        raise ValueError("Unresolved calibration or unknown delay")
    error = duration*hypot(reader.half(price), d*reader.half(exchange)/2)+2*counts.ERROR
    return [cos(duration*energy), m/energy*sin(duration*energy), error]


def forecast(data):
    return [dict(case=c, wave=k, duration=t,
                 prediction=flight(k, t, data[c]["bills"][0]["price"], data[c]["scale"]["gain"]))
            for c in ("add", "remove") for k in meter.reserved() for t in (1, 3)]
