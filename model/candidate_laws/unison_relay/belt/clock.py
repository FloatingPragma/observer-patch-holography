"""One unreset hand from 16 into 11. Infer rates from received records and calibrated probes."""

from functools import lru_cache
import json
from math import pi, sqrt

from flint import arb, ctx
import numpy as np

from ...chime import ports
from ...unison_loom import balance, reader
from ...unison_reply import front, packet
from . import runs

RHO = (3 + sqrt(5)) / 2
AXIS = np.outer(ports.N[1], ports.N[1])
LOW = pi / 6
EDGE = 10
PAD = 1e-9


def turn(age):
    out = np.zeros((5, 5), complex)
    out[:3, :3] = AXIS + np.exp(-1j * age * LOW) * (np.eye(3) - AXIS)
    out[3:, 3:] = np.eye(2) * np.exp(-1j * age * LOW * RHO)
    return out


@lru_cache
def phase_at(g, c_bytes):
    """Arb enclosure from the first gain on 1–2 and the reported ring diagram."""
    with ctx.workprec(128):
        return central_angle(g, np.frombuffer(c_bytes, dtype=np.int8).reshape(30, 12))


def central_angle(g, c):
    e = np.array([arb(int(v)) for v in [-1] + [0] * 29], dtype=object)
    u = e / 3
    for _ in range(2, g):
        v = u @ c
        force = np.array(
            [((x / 3).sin() + (x / 2).sin()) * 12 / 25 for x in v], dtype=object
        )
        e = e - c @ force
        u += e / 3
    return u[EDGE]


def path(i, t, g, q):
    """Use only the contacts, appointment orders and opening contrasts."""
    m = reader.layout(i)
    d = balance.design(i)[0]
    c = balance.loops(i, d).astype(np.int8)
    w = d[np.array(runs.SIDE)].sum(axis=0)
    np.testing.assert_array_equal(w @ c, 0)
    np.testing.assert_array_equal(m.pair[EDGE], [11, 16])
    gains = front._gains(m, front._words(i)[:g], t["lab"][:g])
    wanted = np.zeros_like(gains)
    wanted[0] = q * w
    wanted[0, 0] = -1
    wanted[g - 1, EDGE] = -1
    np.testing.assert_array_equal(gains, wanted)
    if w[EDGE] or set(np.ravel(m.pair[np.flatnonzero(w)])) & {11, 16, 1, 2}:
        raise ValueError("cut overlaps clock or pulse")
    z = (t["lo"][:g] - t["hi"][:g]) / sqrt(12)
    np.testing.assert_allclose(abs(z[0]), 2 * pi, rtol=0, atol=1e-12)
    p = phase_at(g, c.tobytes())
    lookup = {tuple(ends): k for k, ends in enumerate(m.pair)}
    # Compress gate chronology into one local rotation per free turn.
    factors = []
    for k, lab in enumerate(t["lab"][:g]):
        current = np.eye(5, dtype=complex)
        start = list(lab[16])
        legs = [(16, start)]
        if k == g - 1:
            end = list(lab[11])
            legs = [(16, start[: start.index(11) + 1]), (11, end[end.index(16) + 1 :])]
        for home, peers in legs:
            if home == 11:
                current = np.exp(-float(p) * reader.Y.diagonal())[:, None] * current
            for peer in peers:
                edge = lookup[tuple(sorted((home, peer)))]
                angle = z[k, edge] * (1 if home < peer else -1)
                current = ports.pulse(m.port[edge], angle) @ current
        factors.append(current)
    return p, np.array(factors)


def probability(factors, phase=0, rate=1):
    ray = np.array([1.0, 0, 0, np.exp(1j * pi * phase / 2), 0]) / sqrt(2)
    for k, rotation in enumerate(factors):
        ray = rotation @ turn(rate if k else 1) @ ray
    return float(abs(ray[0] - 1j * ray[3]) ** 2 / 2)


def profile(g, p, j, r):
    """Arb formula for full rotations, with r applied after the first deposited gain."""
    a = (5 - arb(5).sqrt()) / 10
    b = 1 - a
    t = (1 + (g - 1) * r) * arb.pi() / 6
    v = 5 * p / 6 + j * arb.pi() / 2 - t * (3 + arb(5).sqrt()) / 2
    return (
        a * a
        + b * b
        + 1
        + 2 * a * b * t.cos()
        + 2 * a * v.sin()
        + 2 * b * (v + t).sin()
    ) / 4


def cover(observations, bits=22, pad=PAD):
    """Enclose the complete intersection in [0,2]. Reject only disjoint images."""
    span = 2**bits
    stack = [(0, 2 * span)]
    accepted = []
    while stack:
        a, b = stack.pop()
        r = arb((a + b) / (2 * span), (b - a) / (2 * span))
        possible = True
        for g, p, j, lo, hi in observations:
            y = profile(g, p, j, r)
            if y < arb(lo) - arb(pad) or y > arb(hi) + arb(pad):
                possible = False
                break
        if possible:
            if b - a > 1:
                midpoint = (a + b) // 2
                stack.extend([(midpoint, b), (a, midpoint)])
            elif accepted and accepted[-1][1] == a / span:
                accepted[-1][1] = b / span
            else:
                accepted.append([a / span, b / span])
    return accepted


def analyse(arms, uniforms):
    shots = {}
    probes = {}
    enclosures = {}
    for case, (key, (i, t, h)) in arms:
        name, n, q, s, g, mode, flip, j, step = case
        if name != key:
            raise ValueError("mismatched delivery")
        if n == 0 or s != -1:
            continue
        if flip or mode != "both" or g not in (5, 6):
            raise ValueError("unexpected gate")
        p, factors = path(i, t, g, q)
        pred = probability(factors, j)
        hit = int(h[g - 1, 11])
        np.testing.assert_array_equal(np.flatnonzero(h[g - 1]), [11])
        if n > 0:
            shots[n, q] = (g, factors, pred, hit)
            continue
        np.testing.assert_allclose(
            abs(t["lo"][:g] - t["hi"][:g]), 2 * pi * sqrt(12), rtol=0, atol=1e-11
        )
        lo, hi = probes.get((g, q, j), (0, 1))
        u = uniforms[key]["uniform"]
        if hi - lo != 2 ** (1 - step) or (hi + lo) / 2 != u:
            raise ValueError("not bisection")
        probes[g, q, j] = (u, hi) if hit == 1 else (lo, u)
        enclosures[g, q, j] = p
        if abs(float(profile(g, p, j, arb(1))) - pred) > 1e-10:
            raise ValueError("full-turn calibration")

    measured = []
    spans = {}
    for (g, q, j), (lo, hi) in probes.items():
        p = enclosures[g, q, j]
        if hi - lo != 2**-16:
            raise ValueError("short calibration")
        y = profile(g, p, j, arb(1))
        if not (y > arb(lo) + arb(PAD) and y < arb(hi) - arb(PAD)):
            raise ValueError("nominal clock failed")
        obs = (g, p, j, lo, hi)
        measured.append(
            dict(
                g=g,
                q=q,
                quarter_turn=j,
                lower=lo,
                upper=hi,
                link_angle=float(p),
                nominal=float(y),
                rate_cover=cover([obs]),
            )
        )
        if not j:
            spans.setdefault(q, []).append(obs)
    joint = {str(k): cover(v) for k, v in spans.items()}

    regular = []
    for n in range(1, 65, 2):
        g, f, pred, hit = shots[n, 1]
        for q in (-1, 0):
            g0, f0, p0, y0 = shots[n, q]
            np.testing.assert_allclose(f, f0, atol=1e-11, rtol=0)
            if (g, hit) != (g0, y0) or abs(pred - p0) > 1e-11:
                raise ValueError("different matched reading")
        regular.append(
            [
                n,
                g,
                hit,
                pred,
                probability(f, rate=0),
                probability(f, rate=1 - 1 / (g - 1)),
                probability(f, rate=1 + 1 / (g - 1)),
                0.5,
            ]
        )
    table = np.array(regular)
    ll = np.log(np.where(table[:, 2:3] > 0, table[:, 3:], 1 - table[:, 3:]))
    gain = ll[:, 0:1] - ll[:, 1:]
    bias = np.mean(table[:, 2] > 0)
    constant = np.log(np.where(table[:, 2] > 0, bias, 1 - bias))
    match = np.prod(1 - abs(table[:, 3:4] - table[:, 4:7]), axis=0)
    return dict(
        regular=regular,
        log_vs=dict(
            zip(
                ("stop", "lose_one", "add_one", "fair"),
                gain.sum(0).tolist(),
                strict=True,
            )
        ),
        matched=len(shots),
        bias=float(bias),
        log_vs_fitted_bias=float((ll[:, 0] - constant).sum()),
        coupled_agreement=dict(
            zip(("stop", "lose_one", "add_one"), match.tolist(), strict=True)
        ),
        relaxed=cover(spans[0], bits=18, pad=0.001),
        thresholds=measured,
        joint_rate=joint,
    )


def report():
    with ctx.workprec(128):
        r = analyse(
            zip(runs.cases(), runs.load(), strict=True),
            json.loads(runs.BOOK.read_bytes())["cases"],
        )
    return dict(receipt=packet.digest(runs.BOOK), **r)


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
