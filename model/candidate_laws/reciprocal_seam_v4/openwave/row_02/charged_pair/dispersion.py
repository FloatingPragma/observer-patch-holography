"""Compare a free charge and a compact pair with the same five-count ruler."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ....research.free_records.box import cli
from ...row_30 import waves
from ..three_cells import PROBES
from . import guide, meter, modes
from .guide import CELLS, DISTANT, N, WINDOW, X

STOPS = (0, -20, 20)


def fringes(a, b):
    """Neighbours displaced by one cell, summing over unresolved labels."""
    return [float(np.vdot(t, t).real / 2) for t in (a-b, a+1j*b)]


def isolated(device, k):
    """The upper starts far away. Trace it out at every stop."""
    launch = np.exp(1j*(pi+k)*np.arange(-2, 3))/sqrt(CELLS)
    readings = [[], []]
    for j, ray in enumerate(PROBES):
        v = np.zeros((N, N), complex)
        v[WINDOW, DISTANT] = np.kron(launch, ray)
        for n in (1, 2):
            z = device.release(v, n)
            a, b = z[X:X+2], z[X+2:X+4]
            if j == 0 and n == 1:
                space = fringes(a, b)
            readings[n-1].append(float(np.sum(abs(ray.conj() @ a)**2)))
    return dict(returns=readings, fringes=space)


def crossing(device, *, lower):
    """Start one label at X with the other remote. Two transfers reach X+2."""
    v = np.zeros((N, N), complex)
    v[X, DISTANT] = 1
    z = device.release(v if lower else v.T)
    return float(np.sum(abs((z if lower else z.T)[X+2])**2))


def observe(device, f, offset):
    k = offset/1000
    pair = []
    for v in modes.candidates(f, pi+k):
        z = device.release(v)
        pair.append(fringes(z[X:X+2, :-2], z[X+2:X+4, 2:]))
    return dict(milliradians=offset, single=isolated(device, k), compact=pair)


def gradient(values):
    eps = 5*meter.EPS
    x, y = [5*p-1 for p in values]
    if not x > .9 or not abs(x*x+y*y-1) <= 3*eps:
        raise ValueError("Unresolved spatial phase")
    sine = 5*meter.probability(values[1])-1
    return meter.bounds(meter.iv.atan2(sine, meter.iv.sqrt(1-sine**2)))


def angle(cosine):
    iv = meter.iv
    return iv.atan2(iv.sqrt(1-cosine**2), cosine)


def compare(rows, panels, neutral, charged):
    """Treat the set phases only as labels for matching independent banks."""
    iv = meter.iv
    speed2 = iv.sqrt(meter.probability(neutral))
    p = iv.sqrt(meter.probability(charged))
    clocks = {p["milliradians"]: p for p in panels}
    single = {r["milliradians"]: waves.decode(r["single"]) for r in rows}

    def relative(h, rest, k, zero):
        predicted = rest + speed2*(iv.mpf(k)**2-iv.mpf(zero)**2)
        return meter.bounds(h/predicted-1)

    def common(values):
        a, b = map(gradient, values)
        if max(a[0], b[0]) > min(a[1], b[1]):
            raise ValueError("Branches disagree on translation phase")
        return [min(a[0], b[0]), max(a[1], b[1])]

    zero = common(next(r["compact"] for r in rows if r["milliradians"] == 0))

    # Remove even the small zero-gradient uncertainty before differentiating.
    start = single[0]
    cosine = iv.cos(iv.mpf(start["two"])) + p*(1-iv.cos(iv.mpf(start["k"])))
    delta = angle(cosine)
    scale = dict(speed_squared=meter.bounds(speed2), transfer=meter.bounds(p),
                 half_gap=meter.bounds(delta), gap_over_speed_squared=meter.bounds(delta/speed2),
                 inverse_curvature=meter.bounds(iv.sin(delta)/p))
    out = []
    for row in rows:
        tag = row["milliradians"]
        if tag == 0:
            continue
        lone = single[tag]
        free = relative(iv.mpf(lone["two"])**2, iv.mpf(single[0]["two"])**2,
                        lone["k"], single[0]["k"])
        k = common(row["compact"])
        error = relative((meter.split(clocks[tag])/2)**2,
                         (meter.split(clocks[0])/2)**2, k, zero)
        expected = angle(cosine-p*(1-iv.cos(iv.mpf(lone["k"]))))
        out.append(dict(milliradians=tag, single_k=lone["k"], compact_k=k,
                        predicted_single=meter.bounds(expected), measured_single=lone["two"],
                        single_error=free, compact_error=error))
    return scale, out


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    saved = json.loads(Path(__file__).with_name("weigh.json").read_bytes())
    for key in ("manifest_sha256", "archive_sha256", "holders", "layers"):
        assert chart[key] == saved[key]
    results = []
    for run in saved["backgrounds"]:
        f = run["field"]
        device = guide.Guide(chart["layers"], f)
        neutral = crossing(device, lower=False)
        charged = crossing(device, lower=True)
        rows = [observe(device, f, d) for d in STOPS]
        scale, comparisons = compare(rows, run["panels"], neutral, charged)
        results.append(dict(field=f, neutral_two=neutral, charged_two=charged,
                            readings=rows, scale=scale, comparisons=comparisons))
    return dict(manifest_sha256=chart["manifest_sha256"], backgrounds=results)


if __name__ == "__main__":
    cli(read, __file__)
