"""Certified bounds for adaptive material readings on one fixed trial."""

from fractions import Fraction as Q
from functools import lru_cache
import json
from math import isqrt

import numpy as np

from .. import read as base

c = base.c
D = 2**35
DELTA = 1 / 64


@lru_cache(maxsize=65536)
def term(u, v):
    """Upper numerator for P*(P/q)^(1/64) on denominator D²."""
    u, v = int(u), int(v)
    z = (u * D + v - 1) // v
    for _ in range(6):
        z = isqrt(z * D) + 1
    return u * z


def terms(p, q):
    """Turn a floating proposal into a checked subprobability and exact upper terms."""
    a = np.floor(D * p).astype(np.int64) + 2
    b = np.floor((D - 8) * q).astype(np.int64) + 1
    assert b.min() > 0 and b.sum(axis=-1).max() <= D
    return np.frompyfunc(term, 2, 1)(a, b)


def proposals(p, p1, it=160):
    """Propose references by emphasizing the worst trial and its second choices."""
    nch, ntrial, nset, _ = p.shape
    ix = np.arange(nch * nset)
    p2 = np.repeat(p, nset, axis=0)
    q1 = p1.mean(1)
    q2 = np.broadcast_to(p2.mean(1)[:, None, :, :], (len(q1), 4, nset, 4)).copy()
    v1, v2 = p1 ** (1 + DELTA), p2 ** (1 + DELTA)
    a1, a2 = q1.copy(), q2.copy()
    best1, best2 = q1.copy(), q2.copy()
    best = np.full(len(q1), np.inf)
    for k in range(it):
        z1 = v1 * np.maximum(q1[:, None, :], 1e-10) ** (-DELTA)
        z2 = np.einsum("nxso,nyso->nxys", v2, np.maximum(q2, 1e-10) ** (-DELTA))
        m = (z1 * z2.max(3)).sum(2)
        i = m.argmax(1)
        better = m[ix, i] < best
        best1[better], best2[better] = q1[better], q2[better]
        best = np.minimum(best, m[ix, i])
        target = p1[ix, i]
        a1 += (k + 1) * target
        for j in range(4):
            z = z2[ix, i, j].argmax(1)
            a2[ix, j, z] += ((k + 1) * target[:, j, None]) * p2[ix, i, z]
        q1 = a1 / a1.sum(1, keepdims=True)
        q2 = a2 / a2.sum(3, keepdims=True)
    return p2, best1, best2


def pair(channel, conditional=True):
    """Largest exact moment ceiling for each chart, denominator D⁴."""
    x, y = channel.transpose(3, 0, 1, 2)
    p = np.stack([(1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y], -1)
    nch, ntrial, nset, _ = p.shape
    p1 = p.transpose(0, 2, 1, 3).reshape(-1, ntrial, 4)
    if conditional:
        p2, q1, q2 = proposals(p, p1)
        a = terms(p1, q1[:, None, :])
        for j in range(4):
            follow = terms(p2, q2[:, None, j]).sum(axis=-1).max(axis=-1)
            a[:, :, j] *= follow
        m = a.sum(axis=-1)
    else:
        # A product reference suffices for these charts.
        m = terms(p1, p1.mean(1, keepdims=True)).sum(axis=-1) ** 2
    return m.max(axis=-1).reshape(nch, nset).max(axis=-1)


def factors(channel, held=False):
    labels = []
    for label in (1, 2, 11):
        a = channel[:, c.COUNTS == label]
        if held:
            bounds = np.concatenate([pair(a[:2]), pair(a[2:], False)])
        else:
            bounds = pair(a)
        labels.append([Q(int(u), D**4) for u in bounds])
    # Label zero is a singleton. Sum on each chart before taking the maximum.
    return [
        c.ceil6(max(1 + sum(x ** (32 * r) for x in row) for row in zip(*labels)))
        for r in (2, 4)
    ]


def certificate():
    _, held, formed = c.tables()
    active = [0, 1, 2, 3, 4, 5, 6, 7, 12, 13]
    for a, which in ((held, active), (formed, [6, 7, 8])):
        assert np.where(np.any(a != a[:, :1], axis=(0, 1, 3)))[0].tolist() == which
    return list(
        zip(
            factors(held[:, :, active], True),
            factors(formed[:, :, 6:]),
            factors(formed[:, :, 8:]),
        )
    )


def geometry():
    p = Q(2, 7) * (1 - Q(6, 7) ** 3)
    j = 3 * Q(2, 7**3) * Q(6, 7) ** 4 - Q(2, 7**4)
    eps = Q(1, 10**6)
    assert 12 * 91149111 < eps * c.N / 2
    assert 2 * (eps * c.N / 2) ** 2 / (144 * c.N) > 402
    k, i = (p - j) / 2 + eps, p / 4 + eps
    return k, i


def rate(h, f, r, gift):
    k, i = geometry()
    assert f >= r >= h >= 4
    return (
        c.ln(h) / 4
        + k * c.ln((2**gift) * r / h)
        + i * c.ln(f / r)
        + 65 * c.ln(Q(200, 99)) / c.N
    )


def pilots():
    out = []
    for run in json.loads((c.RUNS / "manifest.json").read_bytes())["runs"]:
        with np.load(c.RUNS / run["archive"]) as data:
            rows, links = data["primary_rows"], data["neighbors"]
            a = np.where((rows[:, 2] == 2) & (rows[:, 22] == 1))[0]
            partner = links[a, rows[a, 3]]
            receiver = links[a, rows[a, 23]]
            own = receiver == partner
            assert ((receiver[own] % 4) == 3).all() and (a < partner).all()
            assert (abs(rows[a, 0].astype(int) - rows[partner, 0]) == 2).all()
            out.append(
                dict(
                    level=run["level"],
                    through_formation=int(own.sum()),
                    different_route=int((~own).sum()),
                )
            )
    return out


def read():
    prior = base.HERE / "record.json"
    assert base.read() == json.loads(prior.read_bytes())
    k, i = geometry()
    bounds = {}
    for copies, measured, caps in zip(
        (2, 4),
        certificate(),
        (("4.246", "5.727", "5.059"), ("4.516", "8.628", "6.542")),
    ):
        h, f, r = map(Q, caps)
        assert all(Q(str(x)) <= Q(y) for x, y in zip(measured, caps))
        ceiling = [c.ceil6(rate(h, f, r, b)) for b in (0, 1)]
        independent = (
            k * c.ln(2)
            + (Q(5, 28) + Q(1, 10**6)) * c.ln(h)
            + i * c.ln(f)
            + 65 * c.ln(Q(200, 99)) / c.N
        )
        bounds[str(copies)] = dict(
            held=float(h),
            through_formation=float(f),
            different_route=float(r),
            fixed_sign=ceiling[0],
            selectable_sign=ceiling[1],
            independent_nominees_selectable_sign=c.ceil6(independent),
        )
    assert bounds["2"]["selectable_sign"] < c.P < bounds["4"]["selectable_sign"]
    assert bounds["4"]["fixed_sign"] < c.P
    return dict(
        release="20261203-electric-seams-v1",
        level202_manifest_sha256=c.RUN,
        chart_table_sha256=c.TABLE,
        enclosure_sha256=c.digest(prior),
        complete_spheres=pilots(),
        owners=str(c.N),
        success_minimum=0.99,
        failure_upper_over_fresh_loads="exp(-400)",
        births_per_owner_upper=str(k),
        through_formation_per_owner_upper=str(i),
        target_nats_per_owner=float(c.P),
        moment_order="65/64",
        denominator=D,
        factors_and_nats_per_owner_upper_by_matched_reads=bounds,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable audit assertions")
    print(json.dumps(read(), indent=2))
