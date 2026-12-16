"""Compare a v4 phase clock against the two Doppler factors of a stored ion."""

from itertools import product
import json
from math import sqrt
from pathlib import Path

from flint import ctx
import numpy as np
from scipy.optimize import brentq

from . import centre_current as cc, pair_action as pa

b = pa.b
OUT = Path(__file__).with_suffix(".json")
# Botermann et al., arXiv:1409.7951, Table I. Frequencies and widths in MHz.
LAB = (
    (546455143.0, 0.43),
    (546474960.7, 0.43),
    (777210326.98, 1.25),
    (384225534.98, 1.6),
)


def compare(lab, swap):
    a, d, p, s = lab
    if swap:
        d, a = a, d
    r, t = p / a, s / d
    return (r - t) / (r + t), sqrt(r * t) - 1, 2 * r * t / (r + t)


def calibration(swap):
    box = np.array(
        [
            compare(corner, swap)
            for corner in product(*[(v - 5 * e, v + 5 * e) for v, e in LAB])
        ]
    )
    beta, epsilon, clock = compare([v for v, _ in LAB], swap)
    return dict(
        swap=swap,
        beta=beta,
        epsilon=epsilon,
        clock=clock,
        clock_box=[min(box[:, 2]), max(box[:, 2])],
        beta_box=[min(box[:, 0]), max(box[:, 0])],
        epsilon_box=[min(box[:, 1]), max(box[:, 1])],
    )


def fringe(f, pitches):
    """One yes/no detector per copy. A second holder measures the spatial beat."""
    v = np.zeros((2 * b.CENTRE, 2 * b.CENTRE, 2), complex)
    for k, q in enumerate(pitches):
        ray = b.lines(f, q)[1][:, k].reshape(2, -1)
        for x in range(-4, 6):
            v[b.CENTRE + x, b.CENTRE + x + b.OFFSETS, k] = (
                np.exp(1j * (np.pi + q) * (x // 2)) * ray[x % 2] / sqrt(5)
            )

    def counts(w):
        return (abs(w[..., 0, None] + b.Z * w[..., 1, None]) ** 2).sum(axis=(0, 1))

    norms = counts(v)
    raw = []
    for index in (0, 2, 0, 0):
        if len(raw) >= 2:
            for t in (0, 1):
                b.turn(v, f, t)
        i = b.CENTRE + index
        raw.append(counts(v[i : i + 1]) / norms)
    c = (np.array(raw) * norms) @ b.Z.conj() / 4
    return dict(
        norms=norms.tolist(),
        rates=np.array(raw).tolist(),
        contrast=float(min(abs(c))),
        half_pitch=np.angle(c[1] / c[0]) / 2,
        half_angle=-np.angle(c[3] / c[0]) / 4,
    )


def currents(f, q):
    r = cc.sample(f, q)
    return np.subtract(r["before"], r["after"])


def speed(f, matched):
    a = pa.coefficients(f)
    with ctx.workprec(128):
        x, y = a["lower_q2"], a["upper_q2"]
        c2 = 4 * a["gap"] * x * y / (x + y) if matched else a["speed_squared"]
        return float(c2.sqrt())


def select(f, goal, matched):
    def root(fun):
        return brentq(fun, 0.0, 0.03, xtol=1e-15)

    if matched:
        return [
            -root(lambda u: currents(f, -u)[0] - goal),
            root(lambda u: currents(f, u)[1] - goal),
        ]
    q = root(lambda u: (currents(f, -u)[0] + currents(f, u)[1]) / 2 - goal)
    return [-q, q]


def control(beta):
    # m=c=1. A square-root wave and its charge current give zero.
    q = beta / sqrt(1 - beta**2)
    w = sqrt(1 + q * q)
    return (w - q * (q / w)) / sqrt(1 - beta**2) - 1


def trial(f, lab, matched, target=0.15):
    c = speed(f, matched)
    pitches = select(f, lab["beta"] * c if lab else target, matched)
    rest = pa.gap_readout(f)["half_angle"]
    beat = fringe(f, pitches)
    rates = [cc.sample(f, q) for q in pitches]
    u, w = [r["before"][k] - r["after"][k] for k, r in enumerate(rates)]
    v = (u + w) / 2
    beta = v / c
    clock = (beat["half_angle"] - v * beat["half_pitch"]) / rest
    eps = clock / sqrt(1 - beta**2) - 1
    return dict(
        field=f,
        matched=matched,
        swap=lab["swap"] if lab else None,
        c=c,
        profiles=rates,
        fringe=beat,
        branch_speeds=[u, w],
        beta=beta,
        rest=rest,
        clock=clock,
        epsilon=eps,
        square_root_control=control(beta),
    )


def result():
    data = [calibration(swap) for swap in (False, True)]
    return dict(
        manifest=b.sg.PIN,
        sites=b.source(-1)[0],
        laboratory=data,
        matched_controls=[trial(f, None, True) for f in (-1, 0)]
        + [trial(0, None, True, 0.1499)],
        reports=[
            trial(f, lab, matched)
            for f, lab, matched in product((-1, 0), data, (False, True))
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
