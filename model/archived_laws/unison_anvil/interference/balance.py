"""Weight by phase before the flight and by electric work after it."""

from ..weigh import paired, agree, obs
from ...unison_tally.meters import require
import numpy as np
from collections import Counter

U = 1000000


def launch(t, d, g, h, q, m):
    v = d / t
    if v.l <= 0 or v.h >= 1:
        return
    kick = q * t * (g + h) / 2
    mean = (m * m / (1 - v * v) + kick * kick / 4).root()
    p = mean * v + kick / 2
    if p.l > 0:
        return mean + kick * v / 2, p


def hit(E, p, d, g):
    W = d * (g - d / 2)
    y2 = p * p + W * (2 * E + W)
    if y2.l <= 0 or (E + W).l <= 0:
        return
    y = y2.root()
    spent = d * (2 * E + W) / (p + y)
    if spent.h >= 1:
        return
    if max(y.width(), (E + W).width()) > 0.02:
        return
    return y, E + W, spent


def reweigh(p, y, g, h):
    W = (g - h) * (g + h) / 2
    if W.admits(0):
        return
    E = ((y - p) * (y + p) / W - W) / 2
    if E.l <= p.h:
        return
    m = ((E - p) * (E + p)).root()
    if m.width() <= 0.02:
        return m


def reunion(data, near, states, arm):
    n = len(near)
    counter = Counter()
    examples = []
    edge = data[:, :, 6:84].reshape(len(data), n, 3, 26)
    meter = data[:, :, 102:-2].reshape(len(data), n, 3, 12)
    ctrl = data[:, :, 84:90].reshape(len(data), n, 3, 2)
    lonely = edge[:, :, :, 10].sum(axis=2) == U
    for t, b, y in np.argwhere(
        (meter[:-1, :, :, 4] == U)
        & (data[:-1, :, 3:6].sum(axis=2)[:, :, None] == U)
        & (ctrl[1:, :, :, 0] == 0)
        & lonely[:-1, :, None]
    ):
        if t < 2:
            continue
        c = near[b, y]
        k = list(near[c]).index(b)
        if not lonely[t, c]:
            continue
        qs = states[t][min(b, c), max(b, c)]
        if any(s[0] >= 0 for s in qs):
            continue
        x = int(data[t, b, 3:6].argmax())
        timed = paired(data[:, b], t, x, y)
        if timed is None or timed[-1] is None:
            continue
        q, phi, theta, tau, m = timed
        counter["timed"] += 1
        T, d, G, H = [obs(u / U) for u in edge[t, b, y, [1, 2, 14, 15]]]
        init = launch(T, d, G, H, q, m)
        if init is None:
            continue
        g = obs(edge[t + 1, b, y, 14] / U)
        pilot = int(edge[t + 1, b, y, 25] // U)
        require(abs(pilot) == 1, "pilot")
        # No pressure or power at either end. Require opposite predictions
        # of an actual landing before the next mark.
        forward = hit(*init, 1 - d, q * g)
        backward = hit(*init, d, -q * g)
        if not forward or not backward:
            continue
        counter["issued"] += 1
        far = pilot * (-1 if arm != "blind" else 1) == 1
        home, port, expected = (c, k, forward) if far else (b, y, backward)
        z, E, dt = expected
        if far:
            counter["far"] += 1
        if q < 0:
            counter["negative"] += 1
        if qs == {(-1, 0, 0, 0)}:
            counter["minus"] += 1
        # Reveal both landings and the numbers on the instrument now.
        h, j = (data[t + 1, c, 3 + k], data[t + 1, b, 3 + y])
        if not (h if far else j) or (j if far else h):
            counter["wrong"] += 1
            continue
        counter["landed"] += 1
        if max(h, j) != U:
            continue
        observed, power = [obs(v / U) for v in meter[t + 1, home, port, :2]]
        counter["resolved"] += 1
        if not (agree(z, observed) and agree(E, power)):
            counter["disagree"] += 1
            continue
        counter["impact"] += 1
        a = edge[t + 1, home, port]
        if a[0] != U:
            continue
        counter["single"] += 1
        require(agree(dt, obs(a[1] / U)), "duration")
        # Two pressure readings and two voltages only.
        w = reweigh(
            obs(abs(edge[t, home, port, 16]) / U),
            observed,
            obs(a[14] / U),
            obs(a[15] / U),
        )
        if not w:
            continue
        counter["weighed"] += 1
        if agree(w, m):
            counter["agree"] += 1
        if far:
            counter["weighed_far"] += 1
        if qs == {(-1, 0, 0, 0)}:
            counter["weighed_minus"] += 1
        examples.append(
            dict(
                a=int(near[b, x]),
                b=int(b),
                c=int(c),
                arrival=int(home),
                q=q,
                orientations=sorted(qs),
                source_mark=int(data[t, b, 0]),
                landing=int(data[t + 1, home, 0]),
                first=phi.values(),
                second=theta.values(),
                guide=tau.values(),
                mass=m.values(),
                prediction=[v.values() for v in expected],
                observed=meter[t + 1, home, port, :2].tolist(),
                pressure_before=int(edge[t, home, port, 16]),
                voltages=a[14:16].tolist(),
                weighed=w.values(),
            )
        )
    return dict(counts=dict(counter), examples=examples)
