"""Two complementary scales at the first impact on a fresh isolated body."""

from collections import Counter
import numpy as np
from ..unison_tally.meters import require
from ..unison_aperture.inverse import Band, obs
from ..unison_aperture.watch.read import angle, observed, spectrometer, agree
from .ledger import rows_at


def scalar(p, y, R, c):
    # Pressure difference before and after the crossing only
    impulse = p * p + y * y + 2 * p * y * c
    if impulse.l <= 0:
        return
    work = impulse / ((R * R + impulse).root() + R)
    energy = ((p - y) * (p + y) / work - work) / 2
    m = (energy - y) * (energy + y)
    if energy.l <= 0 or m.l <= 0:
        return
    w = m.root()
    if w.width() < 0.02:
        return w


def sums(U, V, R, c):
    # Supply just a bound on the product p*y, independent of the differences.
    if (U - V).l <= 0:
        return
    A = (U - V) * (U - V + 2 * R)
    # A=p^2+y^2+2 c p y
    # y^2 = (A - (U^2-V^2))/2 - c p y
    unknown = Band(0, (U * V).h)
    y2 = (U - V) * (R - V) - c * unknown
    m = V * V - y2
    if y2.h < 0 or m.l <= 0:
        return
    if m.root().width() < 0.02:
        return m.root()


def paired(rows, n, i, j):
    if n == 0:
        return
    a, b = (rows[s, 6:84].reshape(3, 26) for s in (n - 1, n))
    incoming = b[i]
    out = b[j]
    if min(-incoming[2], out[2], incoming[1], out[1]) < 100:
        return
    if a[i, 10] != 1e6 or out[10] != 1e6:
        return
    if incoming[0] != 1e6 or out[0] != 1e6 or incoming[9] or out[9]:
        return
    if min(a[i, 8], out[8], 1e6 - a[i, 8], 1e6 - out[8]) < 10:
        return
    q = 1 if out[3] > 0 else -1
    require(all(v[3] == v[2] * q for v in (incoming, out)), "current")
    require(abs(incoming[1] + out[1] - 1e6) <= 1, "duration")
    a0 = rows[n - 1, 90:102].reshape(3, 4)[i, :2] / 1e6
    a1 = rows[n, 90:102].reshape(3, 4)[j, :2] / 1e6
    theta = observed(a0, a1, False)
    phi = angle(a[i, :] / 1e6, out / 1e6)

    def duration(leg):
        t = obs(leg[1] / 1e6)
        d = obs(leg[2] / 1e6)
        return ((t - d) * (t + d)).root()

    local = duration(incoming) + duration(out)
    require(agree(local, theta), "second clock")
    return q, phi, theta, local, spectrometer(phi, theta)


def bounds(inter, a, b):
    return inter[0], inter[1 + (a if (a + 1) % 3 == b else b)]


def weigh(info, tape, name, arm, *, prepared):
    c = Counter()
    examples = []
    for i, contacts in enumerate(info["neighbors"]):
        rows = rows_at(tape["lab"][:, i], "isolated")[1:]
        visits = np.flatnonzero(rows[:, 3:6].sum(axis=1))
        if not len(visits):
            continue
        n = visits[0]
        row = rows[n]
        c["visited"] += 1
        obsq = row[-23:-2].reshape(3, 7)
        if row[3:6].sum() != 1e6 or obsq[:, 4].sum() != 1e6:
            continue
        a, b = int(row[3:6].argmax()), int(obsq[:, 4].argmax())
        c["first"] += 1
        p, U, y, V = map(
            obs,
            [obsq[a, 0] / 1e6, obsq[a, 1] / 1e6, obsq[b, 2] / 1e6, obsq[b, 3] / 1e6],
        )
        R, t = bounds(prepared[name, arm], a, b)
        w = scalar(p, y, R, t)
        z = sums(U, V, R, t)
        if w is not None:
            c["pressure"] += 1
        if z is not None:
            c["totals"] += 1
        if z and w:
            c["both"] += 1
            require(agree(w, z), "comparison")
        control = "flat" if arm == "three" else "three"
        alt = scalar(p, y, *bounds(prepared[name, control], a, b))
        linked = paired(rows, n, a, b)
        if linked is None:
            continue
        c["timed"] += 1
        q, phi, theta, local, m = linked
        if w is not None:
            c["clock_from_pressure"] += 1
            require(agree(w * local / 2, phi), "first clock")
        if m is None:
            continue
        if alt is not None:
            c["control"] += 1
            c["wrong_match"] += int(agree(alt, m))
        if z is not None:
            require(agree(z, m), "totals against clock")
            c["sum_clock"] += 1
        if w is None:
            continue
        require(agree(w, m), "pressure against clock")
        c["clock"] += 1
        c["neg"] += int(q < 0)
        examples.append(
            dict(
                home=i,
                mark=int(row[0]),
                q=q,
                ports=[contacts[a], contacts[b]],
                p=p.mid(),
                y=y.mid(),
                U=U.mid(),
                V=V.mid(),
                pressure=w.values(),
                power=z.values() if z else None,
                clock=m.values(),
                guide=local.values(),
                second=theta.values(),
                first=phi.values(),
                control=alt.values() if alt else None,
            )
        )
    return dict(counts=dict(c), examples=examples), {}


def prepare(pilot):
    """Use all resolved pilot comparisons on the same hand and instrument."""
    prepared = {}
    for hand in ("spindle", "loom"):
        for arm in ("three", "flat"):
            sol = [
                s["solution"]
                for k, x in pilot.items()
                if k.startswith(hand) and k.endswith(arm)
                for s in x["examples"]
            ]
            inter = [
                Band(max(v[0] for v in column), min(v[1] for v in column))
                for column in zip(*sol)
            ]
            require(len(inter) == 4, "calibration")
            prepared[hand, arm] = inter
    return prepared
