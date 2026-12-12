"""Four flashes with a clock in place of a transverse survey."""

from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance import (
    control as c,
    flashes as f,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.clock_ring.measure import hand

HERE = Path(__file__).resolve().parent


def recover(obs):
    """The only inputs are tip openings, relay deflections and frequency ratios."""
    if "length_at_return" in obs:
        raise ValueError("Supply no length")
    # Reuse the earlier dimensionless solver at arbitrary scale. Discard
    # both its chord length and its absolute curvature.
    out = c.reduce(dict(obs, length_at_return="1"))
    C = F(out["C"])
    lam = list(map(F, out["centre"]))
    s = list(map(F, out["corrected_products"]))
    ratio = [F(b) / F(a) for a, b in zip(obs["at_send"], obs["at_return"], strict=True)]
    pairs = dict(zip(c.pairs(len(s)), ratio, strict=True))
    e0 = c.root(pairs[0, 1] * pairs[0, 2] / pairs[1, 2])
    e = [e0] + [pairs[0, i] / e0 for i in range(1, 4)]
    p = sum(lam[i] * c.root(C * e[i] / s[i]) for i in range(4))
    q = sum(lam[i] * c.root(C / (e[i] * s[i])) for i in range(4))
    if p < 1 or q < 1:
        raise ValueError("Unphysical Lorentz factor")
    return C, p, q


def turn(C, p, q):
    """Return tanh of each dimensionless proper leg for rational controls."""
    if C <= 1 or min(p, q) <= 1:
        raise ValueError("Need a bent timelike path and positive curvature")
    sz, cz = 2 * c.root(C * (C - 1)), 2 * C - 1
    a, b = c.root(p * p - 1), c.root(q * q - 1)
    return sz * b / (b * p * cz + a * q), sz * a / (a * q * cz + b * p)


def controls():
    # Tilt only the two endpoint velocities in equal and opposite x directions.
    obs = c.observe(moving=False)
    del obs["length_at_return"]
    assert recover(obs) == (F(25, 16), 1, 1)
    scale = [F(5, 4) - F(3, 4) * x for x in (1, 0, 0, F(-1, 3), 0)]
    for key in ("at_send", "at_return"):
        obs[key] = [
            str(F(v) / scale[i] / scale[j])
            for v, (i, j) in zip(obs[key], c.pairs(5), strict=True)
        ]
    obs["relay"] = [
        [x, str(F(y) / g), str(F(z) / g)]
        for (x, y, z), g in zip(obs["relay"], scale, strict=True)
    ]
    C, p, q = recover(obs)
    assert (C, p, q) == (F(25, 16), F(5, 4), F(5, 4))
    a, b = turn(C, p, q)
    assert a == b == F(12, 25)
    # Intersection of the two freely extended paths. Radius 5.
    P, Q = sp.Matrix([-15, 0, 0, 0, 25]) / 4, sp.Matrix([15, 0, 0, 0, 25]) / 4
    up, uq = sp.Matrix([25, 12, 0, 0, -15]) / 16, sp.Matrix([25, -12, 0, 0, 15]) / 16
    X = (P + 5 * a * up) / sp.sqrt(1 - a * a)
    assert X == (Q - 5 * b * uq) / sp.sqrt(1 - b * b)
    assert (1 + a) / (1 - a) == F(37, 13)
    return dict(
        observations=obs,
        C=str(C),
        gammas=[str(p), str(q)],
        leg_tangents=[str(a), str(b)],
        elapsed="5 log(37/13)",
        Lambda="3/25",
    )


def read_clock(span, rng):
    # Two arms, two quadratures, nine copies per arm.
    pairs = hand.hand_counts(0, span, 1, rng.uniform(-3, 3), 9, rng)
    lo, hi = hand.elapsed(pairs, 36)
    assert lo <= span <= hi
    return dict(pairs, interval_radians=hand.outward((lo, hi)))


def record():
    src, cols, n, d, *_ = f.pilot.geometry()
    signs = f.pilot.signs(cols)
    rims = {i: f.sky.rim(cols[i], n[i]) for i in [2, *f.SEND]}
    assert len({v for a in rims.values() for e in a for v in e}) == 30
    assert all(len(col) == 6 for col in rims.values())
    assert f.pilot.HOME in {u for e in rims[2] for u in e}

    def route(x, receivers):
        for now in [x, *f.pilot.direct(cols, n, x, 3)]:
            assert all(all(not now.get(e, 0) for e in rims[i]) for i in receivers)
            assert all(len(signs[e]) == 2 for e in now)
        final = list(f.pilot.direct(cols, n, x, 4))[-1]
        return [[-cols[i][e] * final.get(e, F(0)) for e in rims[i]] for i in receivers]

    forward = route(cols[2], f.SEND)
    back = [route(cols[i], [2])[0] for i in f.SEND]
    assert all(sum(a) == sum(b) > 0 for a, b in zip(forward, back, strict=True))
    reply = {e: x for i in f.SEND for e, x in cols[i].items()}
    total = route(reply, [2])[0]
    assert total == list(f.code(back, (1, 1, 1, 1)))
    assert f.receiver(back)["word_count"] == 81
    moments = sp.Matrix([f.moment(r) for r in back])
    assert moments.rank() == 2
    rng = np.random.default_rng(2812619)
    clocks = [read_clock(span, rng) for span in (8, 16)]
    assert clocks[0]["interval_radians"][1] < clocks[1]["interval_radians"][0]

    def show(rows):
        return [list(map(str, r)) for r in rows]

    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        survey_sha256=src["ports_sha256"],
        home=f.pilot.HOME,
        sources=list(f.SEND),
        outgoing=show(forward),
        returning=show(back),
        joint=list(map(str, total)),
        sky_rank=2,
        trials_per_quadrature=hand.SHOTS,
        clocks=clocks,
        control=controls(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
