"""An electric impulse on the stationary profile and a separate charge-current test."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ....research.free_records.box import cli
from . import emission, exchange, guide, meter, modes
from .meter import iv

# Each trial is within 1e-8 of its unit ray at rest. Allow also for
# normalization, finite precision and the mutual overlap of the trials.
RAY_ERROR = iv.mpf(["-5e-8", "5e-8"])
KICK = .001
STOP = 12
CUT = guide.X+2
CELLS = 2*STOP


def right(v):
    return round(float(np.linalg.norm(v[CUT:])**2), 10)


def series(device, v, pitch, stop):
    """Imprint one phase on the lower. Keep the internal profile fixed."""
    cells = (np.arange(guide.N)-guide.X)//2
    raw = device.align(v*np.exp(1j*pitch*cells[:, None]), inverse=True)
    readings = []
    for n in range(stop+1):
        if n:
            device.advance(raw)
        readings.append(right(device.align(raw)))
    return readings


def spread(v):
    """Fill the past cells of the cut with the same rest profile through count 60."""
    packet = np.zeros_like(v)
    r = np.r_[-72:0, 1:73]
    for j in range(CUT-CELLS, CUT+CELLS):
        x = guide.X+j % 2
        packet[j, j+r] = v[x, x+r]*(-1)**((j-guide.X)//2)
    return packet/np.linalg.norm(packet)


def kick_response(device, profile):
    packet = spread(profile)
    runs = [series(device, packet, t, STOP) for t in (KICK, -KICK)]
    delta = [meter.probability(a)-meter.probability(b) for a, b in zip(*runs, strict=True)]
    response = [meter.bounds(CELLS*(b-a)/(2*KICK)) for a, b in zip(delta, delta[1:])]
    return dict(right=runs, response=response)


def cross_current(data):
    """Square the off-diagonal current from four independent launches."""
    if len(data) != 4:
        raise ValueError("Four phases required")
    current = [guide.CELLS*(meter.probability(b)-meter.probability(a)) for a, b in data]
    x, y = (current[0]-current[1])/2, (current[2]-current[3])/2
    return x**2+y**2


def predict(arm, filters):
    # Independent records for a lower at 4926. Copy the sign-resolved measurements
    # only, with the original absolute error allowance on each bank.
    first, second = [emission.price(line["ports"][0]) for line in arm["components"]]
    gap = second-first
    yes, _, cross, _ = filters["second"]["yes_odd_cross_idle"]
    if gap.a <= 0 or gap.b >= iv.pi or yes <= meter.EPS:
        raise ValueError("Unresolved pulse or frequency order")
    pulse = meter.probability(cross)/meter.probability(yes)+RAY_ERROR
    return gap, pulse, pulse*iv.cos(gap/4)**2


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    recorded, signs = [json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
                       for m in (emission, exchange)]
    for data in (recorded, signs):
        assert all(data[key] == chart[key] for key in ("seed", "level", "release",
                                                       "manifest_sha256", "archive_sha256"))
        assert data["source"] == chart["holders"][guide.X:CUT]
    panels = []
    for f, source, sign in zip((-1, 0), recorded["panels"], signs["panels"], strict=True):
        assert f == source["field"] == sign["field"]
        a, b = source["marked"][0], sign["marked"][0]
        assert a["lower"] == b["lower"] == chart["holders"][guide.X]
        gap, pulse, predicted = predict(a, b)
        device = guide.Guide(chart["layers"], f)
        v, w = modes.candidates(f, pi)
        assert abs(np.vdot(v, w)) < 1e-11
        ports = []
        for phase in (1, -1, 1j, -1j):
            trial = v+phase*w
            ports.append(series(device, trial/np.linalg.norm(trial), 0, 1))
        actual = cross_current(ports)+RAY_ERROR
        term = actual*iv.cos(gap/2)/iv.sin(gap/2)
        panels.append(dict(field=f, gap=meter.bounds(gap), pulse=meter.bounds(pulse),
                           predicted=meter.bounds(predicted), ports=ports,
                           measured=meter.bounds(actual), partner=meter.bounds(term),
                           first=kick_response(device, v), second=kick_response(device, w)))
    return dict(release=chart["release"], seed=chart["seed"], level=chart["level"],
                manifest_sha256=chart["manifest_sha256"], archive_sha256=chart["archive_sha256"],
                cut=chart["holders"][CUT], kick=KICK, counts_per_sweep=len(chart["layers"]),
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
