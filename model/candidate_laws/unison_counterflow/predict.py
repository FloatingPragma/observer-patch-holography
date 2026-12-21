"""Prediction from an incoming flow, the preceding address and the public opening gains."""

from .node import Band, obs, E, Z, box, require
import numpy as np
from collections import Counter

CAL = {
    "spindle": Band(0.37491996807379685, 0.3750924426314929),
    "loom": Band(0.49983308794949155, 0.5001915935970894),
}


def forward(mu, x, t, q, arrive, leave):
    # x,t are the two measurements received BEFORE departure from the common home.
    v = x / t
    if v.h >= 1 or v.l <= 0:
        return None
    impulse = (q * arrive - x / 2) * t
    mid = (mu * mu / (1 - v * v) + impulse * impulse / 4).root()
    u = mid + impulse * v / 2
    p = mid * v + impulse / 2
    remaining = 1 - t
    return depart(u, p, x, remaining, q * leave)


def depart(u, p, x, remaining, force):
    if p.l <= 0 or (p + (force - remaining / 2) * remaining).l <= 0:
        return None

    # F(v) is increasing here. Retain the interval between a provably
    # negative and a provably positive value. Include both endpoints.
    def F(y):
        return u * y - p - (force - y * remaining / 2) * remaining * (1 - y * y) / 2

    def bound(low):
        a, b = 0.0, 1.0
        for _ in range(42):
            c = (a + b) / 2
            val = F(box(c))
            if val.h <= 0 if low else val.l < 0:
                a = c
            else:
                b = c
        return a if low else b

    speed = Band(bound(True), bound(False))
    out = remaining * speed
    voltage = force - out
    work = (force - out / 2) * out
    phase = u - p * (x + out)
    return out, voltage, u + work, phase, work


def agree(band, value, err=E):
    return band.l - err <= value <= band.h + err


def timely(angle, phase):
    return abs(np.exp(-1.0j * angle.mid()) - phase) <= angle.width() / 2 + 5 * Z


def predict(near, marks, unit, name, t, x, g, h, breaks, i, j, y, e, phase):
    report = Counter()
    first = None
    mu = CAL[name]
    other = CAL["loom" if name == "spindle" else "spindle"]
    port = {frozenset((a, b)): c for c, (a, b) in enumerate(zip(i, j))}
    previous = port[frozenset((0, near[0, 0]))]
    sign = 1
    widest = 0.0
    for s in range(1, len(x)):
        active = np.flatnonzero(y[s - 1] > 0)
        if len(active) != 2:
            sign = None
            continue
        c = port[frozenset(active)]
        if sign is None:
            continue
        if previous != c:
            sign *= -1
            previous = c
        if s < 2 or sign is None:
            continue
        report["spans"] += 1
        if breaks[s, c] != 1 or not E < t[s, c] < 1 - E or abs(x[s, c]) <= E:
            report["incomplete"] += 1
            continue
        source, home, orientation = (i[c], j[c], 1) if x[s, c] > 0 else (j[c], i[c], -1)
        require(marks[s, home] - marks[s - 1, home] == unit[home], "local comparison")
        at = list(near[home]).index(source)
        target = near[home, (at + sign) % 3]
        k = port[frozenset((home, target))]
        direction = 1 if i[k] == home else -1
        arrival = orientation * obs(g[s, c])
        departure = direction * obs(g[s, k])
        choices = [
            q for q in (-1, 0, 1) if abs(g[s, c] - h[s, c] - q * x[s, c]) <= 3 * E
        ]
        require(choices, "unit pulse")
        if len(choices) > 1:
            report["charge_unresolved"] += 1
            continue
        q = choices[0]
        if not q:
            report["free"] += 1
            continue
        args = obs(abs(x[s, c])), obs(t[s, c]), q, arrival, departure
        pred = forward(mu, *args)
        if pred is None:
            report["unresolved"] += 1
            continue
        held = forward(other, *args)
        # Release the outputs only here. No other phase, position,
        # voltage or power was used in the inversion.
        out, volt, energy, angle, work = pred
        actual = direction * x[s, k]
        witness = phase[s] * phase[s - 1].conjugate()
        require(agree(out, actual), "held flow")
        require(agree(out, y[s, target]) and agree(1 - out, y[s, home]), "held address")
        require(agree(volt, q * direction * h[s, k]), "held voltage")
        require(agree(energy, e[s], 4 * E), "held energy")
        require(timely(angle, witness), "held phase")
        report["predicted"] += 1
        if out.width() < 0.01:
            report["tight"] += 1
        if out.l > E:
            report["new_address"] += 1
        if work.l > 0:
            report["received"] += 1
        if work.h < 0:
            report["returned"] += 1
        widest = max(widest, out.width())
        if held is None:
            report["rival_open"] += 1
        else:
            report["rival_flow"] += int(not agree(held[0], actual))
            report["rival_power"] += int(not agree(held[2], e[s], 4 * E))
            report["rival_phase"] += int(not timely(held[3], witness))
        if first is None:
            first = dict(
                home=int(home),
                from_home=int(source),
                to=int(target),
                marks=[int(marks[u, home]) for u in (s - 1, s)],
                motion=out.values(),
                observed=float(actual),
                phase=angle.values(),
                energy=energy.values(),
                debit=float(e[s]),
                gain=work.values(),
            )
    return dict(counts=dict(report), widest=widest, first=first)
