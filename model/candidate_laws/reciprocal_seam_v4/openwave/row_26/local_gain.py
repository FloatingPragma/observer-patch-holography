"""Propagate sign, repeat and isolated phase errors into two local clock gains."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import pair_clock as clock
from . import phase_capacity

OUT = Path(__file__).with_suffix(".json")
EPS = F("0.000001001")  # 1e-6 raw error plus 1e-9 for numerical/rounding error
DELTA = F("0.00000201")
HALF = F("1.57079632679"), F("1.57079632680")


def gap(p):
    """Enclose log((1-p)/(2p)) by the atanh series, on the positive gap branch."""
    z = (1 - 3 * p) / (1 + p)
    assert 0 < z < 1
    v = sum(2 * z**k / k for k in range(1, 32, 2))
    return v, v + 2 * z**33 / (33 * (1 - z**2))


def limits(p, r, repeat):
    if repeat:
        lo = 4 * (1 - r - EPS) / (1 + 2 * EPS) - 1
        hi = 4 * (1 - r + EPS) / (1 - 2 * EPS) - 1
    else:
        lo, hi = p - EPS, p + EPS
    a, b = gap(hi)[0], gap(lo)[1]
    left, right = (HALF[0] - DELTA) / b, (HALF[1] + DELTA) / a
    return (lo, hi), (a, b), (left, right)


def records(rho, layers):
    p = clock.pair_odds(rho, layers)[:2]
    left, right = (clock.src.repeat_effect(side) for side in (False, True))
    first = clock.src.o.region(rho, 0, 2)
    second = clock.src.o.region(layers[0] @ rho @ layers[0].conj().T, 1, 2)
    r = [
        np.vdot(h, part).real
        for h, part in ((left, first), (right, first), (left, second))
    ]
    assert max(abs(3 - 4 * np.array(r) - p[[0, 0, 1]])) < 1e-12
    step = (np.pi / 2) / clock.gap(p)
    return dict(odd=p.tolist(), repeats=list(map(float, r)), step=step.tolist())


def read():
    meta, samples = phase_capacity.samples()
    states, layers = clock.src.inputs()
    chart = meta["chart"]
    assert chart == clock.src.shared_relays.preparation(4)
    assert chart["holders"][:3] == [291, 290, 481]
    rows = {k: records(samples[k], layers) for k in ("A", "B")}
    isolated = []
    for k in (0, 1):
        x, y, _ = clock.phase_reader(
            dict(holders=chart["holders"][k : k + 2], field=chart["field"][k : k + 1])
        )
        assert max(abs(x - 0.5), abs(y - 1)) < 1e-10
        isolated.append([float(x), float(y)])
    p, r = F(".2238760453"), F(".6940309887")
    for row in rows.values():
        assert max(abs(v - float(p)) for v in row["odd"]) < 1e-10
        assert max(abs(v - float(r)) for v in row["repeats"]) < 1e-10
    bounds = {}
    for use_repeat, name in enumerate(("direct", "local_repeat")):
        interval, s, step = limits(p, r, use_repeat)
        bounds[name] = dict(
            odd=list(map(float, interval)),
            gap=list(map(float, s)),
            step=list(map(float, step)),
            gain_upper=float((step[1] / step[0]) ** 2),
        )
    rows["second_harmonic"] = records(states["second_harmonic"], layers)
    wait = rows["A"]["step"][0]
    for row in rows.values():
        a, b = row["step"]
        row["example_gain"] = float((a + wait) / (a + b))
    return dict(**meta, analyser=isolated, readings=rows, bounds=bounds)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
