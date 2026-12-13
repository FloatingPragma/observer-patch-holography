"""Exchange sign and electric phase tests after the recorded v4 opening."""

from math import pi, sqrt

import numpy as np

from ....research.free_records.box import cli
from . import emission, guide, meter, weigh


def odd(v):
    """Exchange the two occupied ends, carrying the lower's electric path."""
    return float(np.linalg.norm(v-v.T)**2/4)


def extend(shape):
    """Use all 26 cells for the pair midpoint, with no truncation of either tail."""
    v = np.zeros((guide.N, guide.N), complex)
    x, y = np.indices(v.shape)
    r = y-x
    a = 2*((x+y)//4)
    keep = (np.isin(a, emission.APERTURE) & (r != 0)
            & (abs(r) <= shape.shape[1]//2))
    t = r[keep]
    cell = (x[keep]-guide.X)//2
    v[keep] = (shape[x[keep] % 2, t+shape.shape[1]//2-(t > 0)]
               * (-1.)**cell / sqrt(emission.SIZE))
    if abs(np.linalg.norm(v)-1) > 1e-11:
        raise ValueError("Detector aperture clipped a profile")
    return v


def pulse(v):
    """A pi phase at each odd holder if its own charge is minus three thirds."""
    w = v.copy()
    w[1::2] *= -1
    return w


def ratios(gate, joint):
    """Condition separate binary reports on a resolved filter success rate."""
    p = meter.probability(gate)
    if p.a <= 0:
        raise ValueError("Unresolved filter")
    rates = [meter.probability(t)/p for t in joint]
    if any(t.a > 1 for t in rates):
        raise ValueError("Joint rate exceeds filter rate")
    return [meter.bounds(t) for t in rates]


def compare(out, first, second):
    # The successful filter prepares its output. Retain the cost per launch.
    flag = np.vdot(first, out)*first
    yes = float(np.linalg.norm(flag)**2)
    cross = float(abs(np.vdot(second, pulse(flag)))**2)
    idle = float(abs(np.vdot(second, flag))**2)
    rates = [round(p, 10) for p in (yes, odd(flag), cross, idle)]
    sign, driven, control = ratios(rates[0], rates[1:])
    return dict(yes_odd_cross_idle=rates, odd=sign, driven=driven, idle=control)


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    assert len(chart["layers"]) == 5
    panels = []
    x = guide.X
    for f in (-1, 0):
        k, shapes = next(emission.terminal_lines(f))
        assert k == pi
        a, b = map(extend, shapes)
        marked = []
        source = weigh.strict(f)
        for side in (0, 1):
            start = (x+side, x+1-side)
            assert abs(abs(source[start])**2-.5) < 1e-14
            signs = []
            for rate in (guide.RATE/2, guide.RATE):
                device = guide.Guide(chart["layers"], f, rate)
                raw = np.zeros_like(source)
                raw[start] = 1
                signs.append([odd(raw)])
                for n in range(1, emission.DEGREE+1):
                    device.advance(raw)
                    if n in (1, emission.DEGREE):
                        signs[-1].append(odd(raw))
            # The two detectors act on separate copies at the registered rate.
            out = emission.align(device, raw)
            marked.append(dict(lower=chart["holders"][x+side], half_rate=signs[0],
                               registered=signs[1], first=compare(out, a, b),
                               second=compare(out, b, a)))
        panels.append(dict(field=f, strict_odd=odd(source), marked=marked))
    return dict(release=chart["release"], seed=chart["seed"], level=chart["level"],
                manifest_sha256=chart["manifest_sha256"],
                archive_sha256=chart["archive_sha256"], source=chart["holders"][x:x+2],
                counts=[0, 5, 5*emission.DEGREE], resolution=meter.EPS,
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
