"""Compare three estimates of the interior half gap on the same release."""

import json

from flint import arb
import numpy as np

from . import experiment as e, fringes as f, reader, spatial, spectrum


def calibration(counts):
    radius = (arb(20)/f.N).sqrt()+arb("7e-11")
    return [arb(int(k))/f.N+arb(0, radius) for k in counts[0]]


def recenter(points, errors, offset):
    centered = np.angle(np.exp(1j*(points+float(offset.mid()))))
    return [arb(float(centered[j]), float(errors[j])+1e-12)+arb(0, offset.rad())
            for j in np.argsort(centered)]


def offset(data, name, n, field):
    case = name+str(n)
    tick = reader.clock(reader.readings(data, case)).step
    # The neutral launch fixes the common exchange angle. The registered
    # price differences are in units of one H,Y phase.
    g = reader.readings(data, name+"_neutral")[0, 1][0].sqrt().acos()
    return 2*g + (field**2 - (field+3)**2 + 1.5)*tick


def modes(data, name, field, counts):
    n = len(data["plans"][name]["indices"])+1
    values, error = spectrum.phasors(counts, f.N)
    points, bands = spectrum.recover(values, error, n, f.SHIFTS)
    origin = offset(data, name, n, field)
    return recenter(points, bands, origin), points, bands, origin


def wave_number(rows):
    # On the near branch a two-site observation resolves 0 < q < pi/4.
    c = spatial.contrast(rows, 2)
    if not abs(c) < 1:
        raise ValueError("No oscillatory wave number on the near branch.")
    q = c.acos()/4
    for spacing in range(4, 17, 2):
        c = spatial.contrast(rows, spacing)
        if abs(c) < 1:
            angle = c.acos()
            candidates = [(angle*sign+2*i*arb.pi())/(2*spacing)
                          for sign in (-1, 1) for i in range(spacing+1)]
            matches = [z for z in candidates if z.overlaps(q)]
            if len(matches) != 1:
                raise ValueError("Unresolved alias between spatial surveys.")
            q = q.intersection(matches[0])
        elif not (2*spacing*q).cos().overlaps(c):
            raise ValueError("Incompatible spatial contrast.")
    return q


def dispersion(rows, continuous=False):
    pairs = []
    for w, q in rows:
        if continuous:
            pairs.append((q*q, w*w))
        else:
            pairs.append((4*q.sin()**2, 4*(w/2).sin()**2))
    (x, y), (a, b) = pairs[0], pairs[-1]
    slope = (b-y)/(a-x)
    intercept = y-slope*x
    checks = [(v-intercept-slope*u) for u, v in pairs[1:-1]]
    return intercept, slope, checks


def origin_needed(rows, i, j, k):
    """A common additive angle allowing a continuous mass shell on three lines."""
    w, q = rows[i]
    v, r = rows[j]
    u, t = rows[k]
    a = (r*r-q*q)/(t*t-q*q)
    den = 2*((v-w)-a*(u-w))
    if 0 in den:
        raise ValueError("The frequency shift is unresolved.")
    return -(v*v-w*w-a*(u*u-w*w))/den


def infer(data, survey, counts):
    _, points, bands, origin = modes(data, "sphere", -3, counts)
    boundary, *moving = spatial.intensities(survey, points, bands, calibration(counts))
    line, wall = boundary
    if not spatial.contrast(wall, 2) > 1:
        raise ValueError("No resolved evanescent line.")
    decay = spatial.contrast(wall, 2).acosh()/4
    for spacing in range(4, 17, 2):
        decay = decay.intersection(spatial.contrast(wall, spacing).acosh()/(2*spacing))
    rows = [(w+origin, wave_number(profile)) for w, profile in moving]
    intercept, slope, held = dispersion(rows)
    gap = 2*(intercept.sqrt()/2).asin()
    energy = line+origin
    continuation = 4*(energy/2).sin()**2 + 4*slope*decay.sinh()**2
    tick = reader.clock(reader.readings(data, "sphere80")).step
    free = [origin_needed(rows, *triple) for triple in [(0, 1, 4), (1, 3, 4)]]
    return dict(rows=rows, slope=slope, gap=gap, held=held, origin=free,
                continuous=dispersion(rows, True)[2], edge=energy, decay=decay,
                edge_gap=2*(continuation.sqrt()/2).asin(),
                per_phase=gap/tick, speed=2*(slope*gap/gap.sin()).sqrt()/tick,
                inertia=tick*gap.sin()/(4*slope))


if __name__ == "__main__":
    data = json.loads(e.OUTPUT.read_bytes())
    survey = json.loads(spatial.OUTPUT.read_bytes())
    for key, counts in f.observations():
        name, price = key.split("-")
        frequencies, _, _, _ = modes(data, name, -int(price), counts)
        middle = len(frequencies)//2
        print(key, "central three", [w.str(8, more=True) for w in frequencies[middle-2:middle+1]])
        if key == "sphere-3":
            result = infer(data, survey, counts)
            for w, q in result.pop("rows"):
                print("angle", w.str(8, more=True), "wave number", q.str(8, more=True))
            for k, v in result.items():
                print(k, v if isinstance(v, list) else v.str(8, more=True))
