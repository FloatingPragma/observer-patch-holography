"""Electric phase from opposite detector settings. No fitted clock or hidden link."""

from itertools import product
import json
from flint import acb, arb, ctx
import numpy as np

from ...unison_reply import front, packet
from . import far_runs as runs
from .phase_math import ledger
from .phase_test import bounds, bracket

OUT = runs.HERE / "far_phase.json"
POL = (-1, 0, 1)
PAD = 1e-9


def directed(i, t, h):
    """The tag from 11 crosses whenever its site exchanges a unit."""
    mesh = front.field.layout(i)
    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    f = front._gains(mesh, front._words(i), t["lab"])
    use = np.zeros_like(f)
    home = 11
    for k, lab in enumerate(t["lab"]):
        for a, b in front._contacts(lab):
            e = index[a, b]
            if home in (a, b) and f[k, e]:
                use[k, e] = 1 if home == a else -1
                home = b if home == a else a
        if bool(h[k, home]) != (k == len(h) - 1):
            raise ValueError("tag read at wrong write")
    if home != 5:
        raise ValueError("wrong detector")
    return use


def meters():
    paths, visits, instruments = {}, {}, {}
    count = 0
    for case, (key, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        name, end, route, q, _, _ = case
        if key != name:
            raise ValueError("case label")
        runs.validate(i, t, h, end, route, q)
        label = (end, route)
        path = ledger(i, t, runs.belt.SIDE)
        if paths.setdefault(label, path) != path:
            raise ValueError("changed path")
        use = directed(i, t, h)
        np.testing.assert_array_equal(visits.setdefault(label, use), use)
        records = (t["close"], (t["lo"] + t["hi"]) / 2)
        np.testing.assert_array_equal(
            instruments.setdefault((end, route, q), records), records
        )
        count += 1
    if count != 288:
        raise ValueError("missing delivery")
    angles = {}
    for label, (p, m) in instruments.items():
        end, route, q = label
        # Compare each arm to the *neutral stay*. It has zero link angle on
        # all extra excursion contacts through write 7, even at the shorter T.
        p0, m0 = instruments[end, 0, 0]
        use = visits[end, route]
        np.testing.assert_array_equal(visits[end, 0][:7], 0)
        np.testing.assert_array_equal(use[7:], visits[end, 0][7:])
        np.testing.assert_allclose(p[:-1] - p0[:-1], m[1:] - m0[1:], rtol=0, atol=PAD)

        def integrate(delta):
            return -5 * float(np.sum(use[1:] * np.cumsum(delta, axis=0))) / 18

        angles[label] = (integrate(p[:-1] - p0[:-1]), integrate(m[1:] - m0[1:]))
    return paths, angles


def cosine(samples):
    """Use the six threshold intervals alone. Return both signed branches."""
    x = {q: samples[q, 0] - samples[q, 2] for q in POL}
    if x[0].contains(0):
        raise ValueError("neutral contrast unresolved")
    c = (x[1] + x[-1]) / (2 * x[0])
    if not abs(c) < 1:
        raise ValueError("phase sine unresolved")
    positive = (x[-1] - x[1]) / (2 * (1 - c**2).sqrt())
    # Index by sign of the *phase*, not the moment.
    return c, {s: acb(x[0], s * positive) for s in (-1, 1)}


def forecast(stay, angles):
    """Only the negative and neutral stay scans enter this forecast."""
    if set(stay) != set(product((-1, 0), (0, 2))):
        raise ValueError("incorrect calibration set")
    re = stay[0, 0] - stay[0, 2]
    total = stay[0, 0] + stay[0, 2]
    negative = stay[-1, 0] - stay[-1, 2]
    angle = angles[0, -1]
    if angle.sin().contains(0):
        raise ValueError("calibration singular")
    im = (re * angle.cos() - negative) / angle.sin()
    out = {}
    for (route, q), turn in angles.items():
        if (route, q) in ((0, -1), (0, 0)):
            continue
        x = re * turn.cos() - im * turn.sin()
        out[route, q, 0], out[route, q, 2] = (total + x) / 2, (total - x) / 2
    return out


def analyse(end, raw, paths, meters):
    samples = {
        (route, q, j): bracket(v) + arb(0, PAD)
        for (t, route, q, j), v in raw.items()
        if t == end
    }
    angles = {}
    for (t, route, q), (p, m) in meters.items():
        if t == end:
            angles[route, q] = arb(p, PAD)
            if not angles[route, q].contains(m):
                raise ValueError("meter disagreement")
    calibrated = {(q, j): samples[0, q, j] for q in (-1, 0) for j in (0, 2)}
    withheld = forecast(calibrated, angles)
    intervals = {}
    for label, target in sorted(withheld.items()):
        if not target.overlaps(samples[label]):
            raise ValueError(("forecast missed", label))
        intervals[",".join(map(str, label))] = bounds(target)

    data, fringes = {}, {}
    for route in (0, 1):
        c, fringes[route] = cosine(
            {(q, j): samples[route, q, j] for q in POL for j in (0, 2)}
        )
        possible = [k for k in range(end) if c.overlaps((arb(5 * k) / 18).cos())]
        m = paths[end, route]["D"]["M"]
        if possible != [abs(m)]:
            raise ValueError("weight unresolved")
        for q in (-1, 1):
            if not (angles[route, q] - angles[route, 0]).contains(arb(-5 * q * m) / 18):
                raise ValueError("meter disagrees with weighted contact count")
        data[str(route)] = dict(
            phase_cosine=bounds(c),
            absolute_angle=bounds(c.acos()),
            compatible_absolute_moments=possible,
            recorded_moment=m,
        )
    # The two routes supply independent sign choices until their neutral
    # fringe ratio is checked against the measured electric phase difference.
    rotation = acb(0, angles[1, 0]).exp()
    accepted, hypotheses = [], []
    for a, b in product((-1, 1), repeat=2):
        candidate = fringes[1][b] / fringes[0][a]
        agrees = candidate.overlaps(rotation)
        if agrees:
            accepted.append([a, b])
        hypotheses.append(
            dict(signs=[a, b], phase=bounds(candidate.arg()), agrees=agrees)
        )
    if accepted != [[-1, -1]]:
        raise ValueError("phase orientation unresolved or changed")
    return dict(
        scans=data,
        alternatives=hypotheses,
        paired_electric_phase={
            f"{r},{q}": list(meters[end, r, q]) for r in (0, 1) for q in POL
        },
        predictions=intervals,
    )


def report():
    paths, fields = meters()
    raw = runs.brackets()
    with ctx.workprec(128):
        return dict(
            receipt=packet.digest(runs.BOOK),
            settlements=len(runs.GROUPS) * runs.DEPTH,
            tolerance=PAD,
            meetings={str(end): analyse(end, raw, paths, fields) for end in (10, 12)},
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
