"""Read a four-home return kernel from one observer's binary histories."""

import json
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx
from scipy.linalg import expm

from ... import dynamics
from ..echo import compare
from ..world.frames import admit
from . import strict_price

OUT = Path(__file__).with_suffix(".json")
# Stop, visits with a recorded miss. The unobserved fourth return is held.
QUESTIONS = (
    (1, ()),
    (2, ()),
    (2, (1,)),
    (3, ()),
    (3, (1,)),
    (3, (1, 2)),
    (4, (1,)),
    (4, (2,)),
    (4, (1, 2)),
)
LAST = (6, -10, 14)


def launch(route, end):
    """One label 5 among 1s. Orient the field from C toward T."""
    names = route["homes"]
    admit(names)
    owners = sorted(names)
    path = [owners.index(h) for h in names]
    order = route["order"]
    links = [(path[k], path[k + 1]) for k in order]
    fields = [(6, 6, end)[k] for k in order]
    stocks = [1] * 4
    stocks[path[0]] = 5
    [((word, electric, tape), weight)] = dynamics.primary(stocks, links, fields).items()
    assert weight == 1 and list(word) == stocks and list(electric) == fields
    assert all(t[2:] == (1, 1, None) for t in tape)
    sec = dynamics.Sector(links, dict(enumerate(stocks)), fields)
    steps = [expm(-1j * sec._generator(layer)) for layer in sec.layers]
    unit = np.eye(4)
    for step in steps:
        unit = step @ unit
    # Fixed earliest outward appointments, derived from contact order alone.
    first = [1, 2, 3] if order == [0, 1, 2] else [2, 3, 4]
    arrival, joint, change = [], [], []
    for station, stop in zip(path[1:], first, strict=True):
        index = next(i for i, w in enumerate(sec.words) if w[station] == 5)
        v = sec.evolve(stop)
        arrival.append(float(abs(v[index]) ** 2))
        yes = np.zeros_like(v)
        yes[index] = v[index]
        # An unread first-arrival check on a separate launch. Keep both branches.
        last = first[0] + len(arrival) * len(steps)
        for tick in range(stop, last):
            step = steps[tick % len(steps)]
            v, yes = step @ v, step @ yes
            shift = abs(yes[0]) ** 2 + abs(v[0] - yes[0]) ** 2 - abs(v[0]) ** 2
            if tick + 1 < last:
                assert abs(shift) < 1e-12 and abs(yes[0]) < 1e-12
        joint.append(float(abs(yes[0]) ** 2))
        change.append(float(shift))
    return unit, arrival, joint, change


def rate(unit, stop, misses=()):
    """Joint probability, no renormalization or postselection."""
    v = np.eye(4)[0]
    for n in range(1, stop + 1):
        v = unit @ v
        if n in misses:
            v[0] = 0
    return float(abs(v[0]) ** 2)


def triangulate(centres, squares):
    """Intersect three circles by differencing their squared distances."""
    a, b, c = centres
    x, y, z = squares
    u, v = b - a, c - a
    p = (x - y + abs(b) ** 2 - abs(a) ** 2) / 2
    q = (x - z + abs(c) ** 2 - abs(a) ** 2) / 2
    det = u.real * v.imag - u.imag * v.real
    if 0 in det:
        raise ValueError("Collinear or unresolved return centres")
    return acb((p * v.imag - q * u.imag) / det, (q * u.real - p * v.real) / det)


def peel(readings, error=0):
    """Six probabilities determine the three link transmissions, even at real phases."""
    x, y, z, t, u, v = [arb(r, error) for r in readings[:6]]
    p = 1 - x
    q = 1 - z / p**2
    det = p**3 - z * (2 * p + y) + x * u - v + (z * (t - u) + y * (v - u)) / x
    return [p, q, det / (p**3 * q**2)]


def decode(readings, error=0):
    """Rates only. Fix one visit phase and choose the positive imaginary branch."""
    x, y, z, *later = [arb(v, error) for v in readings]
    a = acb(x.sqrt())
    real = (y + x**2 - z) / (2 * x)
    if not y - real**2 > 0:
        raise ValueError("Unresolved second return phase")
    b = acb(real, (y - real**2).sqrt())
    t, u, v = later[:3]
    re = (v + t - 2 * u + x**3 - 2 * x * z) / (2 * x)
    dot = (t + x * y - u) / 2
    c = acb(re, (dot - real * re) / b.imag) / a
    d = triangulate((a * c, b**2, a * c + b**2 - x * b), later[3:])
    moments = [acb(1), a, b, c, d]
    gram = acb_mat(
        [
            [moments[j - i] if j >= i else moments[i - j].conjugate() for j in range(4)]
            for i in range(4)
        ]
    )
    coeff = gram.solve(acb_mat([[moments[4 - i]] for i in range(4)]))
    for n in range(5, 9):
        moments.append(sum(coeff[j, 0] * moments[n - 4 + j] for j in range(4)))
    return [abs(moments[n]) ** 2 for n in (4, 8)]


def ranges(homes, survey):
    """Minimum first replies from the independent, zero-field echo survey."""
    visits = []
    for h in homes[1:]:
        i, j = (
            survey["sites"].index(k - survey["short_address_base"])
            for k in (homes[0], h)
        )
        visits.append(survey["distance"][i][j])
    return visits


def report():
    survey = json.loads((compare.HERE / "survey.json").read_bytes())
    calibration = json.loads(strict_price.OUT.read_bytes())
    assert survey["manifest"] == calibration["source"]["manifest"] == compare.PIN
    sharp = calibration["calibration"]
    g, chi = strict_price.decode(sharp["sharp"], sharp["strict"])
    result = {"manifest": compare.PIN, "questions": QUESTIONS, "panels": []}
    for name, route in compare.registration().items():
        distances = ranges(route["homes"], survey)
        assert distances == [1, 2, 3]
        for end in LAST:
            unit, arrivals, joint, change = launch(route, end)
            measured = [rate(unit, *args) for args in QUESTIONS]
            with ctx.workprec(128):
                hops, held = peel(measured), decode(measured)
                hops = [float(x) for x in hops]
                held = [float(x) for x in held]
            result["panels"].append(
                {
                    "route": name,
                    "homes": route["homes"],
                    "visits": distances,
                    "fields": [6, 6, end],
                    "home_inputs": measured,
                    "local_hops": hops,
                    "price_prediction": [
                        strict_price.jump(g, chi, 16 + 8 * e) for e in (6, 6, end)
                    ],
                    "arrival_prediction": np.cumprod(hops).tolist(),
                    "first_arrivals": arrivals,
                    "joint_prediction": (
                        np.cumprod(hops) ** 2 * (1 - np.array([hops[1], hops[2], 0]))
                    ).tolist(),
                    "joint_hits": joint,
                    "home_changes": change,
                    "home_prediction_4_8": held,
                    "unmarked_4_8": [rate(unit, n) for n in (4, 8)],
                }
            )
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
