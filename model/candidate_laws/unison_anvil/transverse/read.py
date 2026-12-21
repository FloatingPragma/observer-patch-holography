"""At a turn, predict a third home's recoil without using either impact pressure."""

from collections import Counter
import numpy as np
from ...unison_tally.meters import require
from ...unison_counterflow.node import Band, obs, E
from ..corner import fit, atlas
from ..ledger import audit, rows_at
from ..weigh import agree, paired

U = 1_000_000


def pressure(row, q, m, inward):
    t, d, g, h = (obs(x / U) for x in row[[1, 2, 14, 15]])
    v = d / t
    if v.h >= 1 or v.l <= -1:
        return
    kick = q * t * (g + h) / 2
    mean = (m * m / (1 - v * v) + kick * kick / 4).root()
    p = -(v * mean + kick / 2) if inward else v * mean - kick / 2
    if p.l > 0:
        return p


def forecast(rows, x, y, k, l, z, dots, radii):
    # No impact pressures, partner trades, or steering taps used here.
    t = paired(rows, 1, x, y)
    if t is None or t[-1] is None:
        return
    q, _, _, _, m = t
    edge = rows[1, 6:84].reshape(3, 26)
    p = pressure(edge[x], q, m, True)
    out = pressure(edge[y], q, m, False)
    if p is None or out is None:
        return
    r, s, d = radii

    # Conditional on opposed normals, D compares transverse pressure
    # channels directly. Keep uncertainty in the carried comparison.
    def project(i):
        if i == k:
            return Band(0)
        return fit.hull(dots[fit.cell((i, k), (l, z))])

    cross = project(x) * p + project(y) * out
    error = (Band(r) + d).h
    predicted = cross + Band(-error, error)
    loss = (1 + p * p + out * out).root() - 1
    work = -loss + Band(-r, (Band(r) + d * d / 2).h)
    # The axial rule leaves the transverse component of C alone.
    limit = Band(max(s, d))
    axial = (2 * limit * (1 + limit * limit)).h
    return dict(
        q=q,
        m=m,
        entry=p,
        exit=out,
        h=predicted,
        w=work,
        axial=Band(-axial, axial),
        flipped=-predicted,
    )


def prepare(info, tape, name):
    n = len(info["neighbors"])
    audit(info, tape, "release", name)
    rows = np.stack([rows_at(tape["lab"][:, h], "release") for h in range(n)], axis=1)
    atlas.clocks(info["neighbors"], tape["lab"], rows[:, :, 0])
    meter = rows[:, :, 102:-2].reshape(len(rows), n, 3, 12)
    work = meter[:, :, :, 8].sum(axis=2)
    impulses = (meter[:, :, :, 1] - meter[:, :, :, 3] - meter[:, :, :, 11]).sum(axis=2)
    previous = (work + impulses).cumsum(axis=0)
    captured = meter[:, :, :, 5].sum(axis=2).cumsum(axis=0)
    return rows, meter, previous, captured


def quiet(total, entries):
    # Each included term has half a count of uncertainty. Before any
    # captures, the reserve is unity. The initial empty mark contributes zero.
    w = obs(total / U, float(entries * E))
    require(w.h >= 0, "negative work above unit reserve")
    if w.admits(0):
        return (w * (2 + w)).root().h


def read(info, tape, name, arm, *, dots, prepared=None):
    near, visits = info["neighbors"], info["partners"]
    rows, meter, total, captured = (
        prepare(info, tape, name) if prepared is None else prepared
    )
    counts = Counter()
    events = []
    eligible = (rows[:, :, 3:6].sum(axis=2) == U) & (meter[:, :, :, 4].sum(axis=2) == U)
    for t, b in np.argwhere(eligible):
        counts["turn"] += 1
        if t < 2 or t + 1 >= len(rows) or captured[t, b]:
            continue
        x = int(rows[t, b, 3:6].argmax())
        y = int(meter[t, b, :, 4].argmax())
        if x == y:
            continue
        c = visits[b][0]
        u = visits[c].index(b)
        if u == 2:
            continue
        d = visits[c][u + 1]
        if captured[t, c] or captured[t, d]:
            continue
        k, l, z = near[b].index(c), near[c].index(b), near[c].index(d)
        # Reconstruct each reserve only until its first relevant contact.
        # B is read before the turn. C and D are read before receiving it.
        r = quiet(total[t - 1, b] + meter[t, b, :, 8].sum(), 12 * (t - 1) + 3)

        def before(h, j):
            ports = [near[h].index(a) for a in visits[h][: visits[h].index(j)]]
            return quiet(
                total[t, h] + meter[t + 1, h, ports, 8].sum(), 12 * t + len(ports)
            )

        s = before(c, b)
        v = before(d, c)
        if None in (r, s, v):
            continue
        counts["quiet"] += 1
        f = forecast(rows[t - 1 : t + 1, b], x, y, k, l, z, dots, (r, s, v))
        if f is None:
            continue
        counts["issued"] += 1
        # Held-out meters first enter here.
        h, w = (obs(a / U) for a in meter[t + 1, c, z, 7:9])
        P, V = obs(meter[t, b, x, 0] / U), obs(meter[t, b, y, 2] / U)
        checks = {
            a: agree(f[a], value)
            for a, value in (
                ("h", h),
                ("w", w),
                ("entry", P),
                ("exit", V),
                ("axial", h),
                ("flipped", h),
            )
        }
        for key, ok in checks.items():
            counts[key] += int(ok)
        if not agree(f["h"], f["axial"]):
            counts["distinct"] += 1
            counts["distinct_h"] += int(checks["h"])
            counts["distinct_axial"] += int(checks["axial"])
            counts["distinct_flip"] += int(checks["flipped"])
        events.append(
            dict(
                homes=list(map(int, (b, c, d))),
                ports=[x, y, k, l, z],
                marks=list(
                    map(int, (rows[t, b, 0], rows[t + 1, c, 0], rows[t + 1, d, 0]))
                ),
                radii=[r, s, v],
                actual=[h.values(), w.values(), P.values(), V.values()],
                forecast={key: val.values() for key, val in f.items() if key != "q"},
                q=f["q"],
                checks=checks,
            )
        )
    return dict(counts=dict(counts), events=events), {}
