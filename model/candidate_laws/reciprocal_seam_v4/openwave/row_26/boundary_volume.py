"""Can the first colour message across a region supply the area response?"""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import regional as r, live_source as s

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
SITES = (291, 290, 481, 483, 480)
BASIS = np.eye(3, dtype=complex)
HELD = np.array([1, 1j, -1]) / np.sqrt(3)
WORDS = np.arange(243).reshape((3,) * 5)
INDEX = [np.moveaxis(WORDS, i, 0).reshape(3, 81) for i in range(5)]
SWAPS = [WORDS.swapaxes(i, i + 1).ravel() for i in range(4)]


def mixtures():
    data = json.loads(r.OUT.read_bytes())
    states, (a, b) = s.inputs()
    ref, uni, h = (states[n] for n in ("reference", "uniform", "second_harmonic"))
    t = data["uniform_fraction"] / data["scale"]
    matched = t * uni + (1 - t) * h
    return (ref, uni, matched), a, b


def visit(rho, age):
    for k in range(age % 2, 4, 2):
        p = SWAPS[k]
        rho = rho + 1j * rho[p]
        rho = (rho - 1j * rho[:, p]) / 2
    return rho


def local(rho, j):
    ind = INDEX[j]
    return rho[ind[:, None, :], ind[None, :, :]].sum(axis=2)


def output(bank, i, j, ray, stop=None):
    """Use native swap orders including the idle sender and distant contacts."""
    age = (i - int(j < i)) % 2
    start = bank[age]
    arm = np.outer(ray, ray.conj())
    rho = np.empty_like(start, dtype=complex)
    s0 = INDEX[i]
    env = sum(start[np.ix_(e, e)] for e in s0)
    rho[s0[:, None, :, None], s0[None, :, None, :]] = arm[:, :, None, None] * env
    for n in range(abs(i - j) if stop is None else stop):
        rho = visit(rho, age + n)
    return local(rho, j)


def gains(rho):
    bank = (rho, visit(rho, 0))
    out = np.zeros((5, 5))
    for i, j in permutations(range(5), 2):
        out[i, j] = (3 * output(bank, i, j, BASIS[0])[0, 0].real - 1) / 2
    return out


def slopes(ref, states):
    # All conditional nine-channel distributions. Tickets are independent of launch.
    logs = np.log(r.channels(ref))
    return np.array(
        [
            -r.tickets()
            @ np.sum((r.channels(a) - r.channels(ref)) * logs, axis=1)
            / r.BUDGET
            for a in states
        ]
    )


def information(c):
    return ((1 + 2 * c) * np.log1p(2 * c) + 2 * (1 - c) * np.log1p(-c)) / 3


def pack(x):
    return np.rint(np.asarray(x) * SCALE).astype(int).tolist()


def read():
    (ref, u, m), _, _ = mixtures()
    regional = json.loads(r.OUT.read_bytes())
    assert list(SITES) == regional["chart"]["holders"]
    cr, cu, cm = (gains(x) for x in (ref, u, m))
    alpha = (cm[0, 4] - cr[0, 4]) / (cu[0, 4] - cr[0, 4])
    rival = (1 - alpha) * ref + alpha * u
    du, dm = slopes(ref, (u, m))
    held = []
    for x in (ref, u, m, rival):
        bank = (x, visit(x, 0))

        def check(i, j, stop=None):
            rho = output(bank, i, j, HELD, stop)
            return np.vdot(HELD, rho @ HELD).real

        held.append([check(4, 0), check(2, 0), check(0, 4, 6)])
    return dict(
        chart=regional["chart"],
        regional_sha256=sha256(r.OUT.read_bytes()).hexdigest(),
        preparations=["reference", "uniform", "matched", "rival"],
        scale=SCALE,
        gains_by_sender=pack([cr, cu, cm, gains(rival)]),
        alpha=pack(alpha),
        held_headers=["480 to 291 at 4", "481 to 291 at 2", "291 to 480 at 6"],
        held=pack(held),
        outer_capacity=pack(information(np.array([cr[0, 4], cu[0, 4], cm[0, 4]]))),
        slopes_uniform_matched=pack([du, dm]),
        matched_minus_rival_slope=pack(dm - alpha * du),
        slope_ratios=pack(dm / du),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
