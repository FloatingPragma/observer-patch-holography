"""Two local receivers, one signed sender and a held prediction at 480."""

from hashlib import sha256
import json
from math import fsum
from pathlib import Path

import numpy as np

from . import local_wave as pulse

OUT = Path(__file__).with_suffix(".json")
UNIT = 2**20 * 27
W = pulse.wall
T = pulse.d.T


def hit(arm):
    # Sum incoherent weights directly. BLAS norm reductions can drift
    # across the packing tolerance on the 243-word environment.
    return fsum((arm.real**2 + arm.imag**2).ravel()) / 2


def trials(z):
    """Reset site 2, retaining the discarded colour as an incoherent index."""
    launches = []
    for sign in pulse.SIGNS:
        x = np.einsum("abcd,f->afcbd", z.reshape(9, 3, 27, -1), [1, sign, 0]).reshape(
            729, -1
        ) / np.sqrt(2)
        stops = []
        for layer in (W.A, W.B, W.A, W.B):
            x = W.turn(x, layer)
            ends = []
            for site in (0, 5):
                a, b, _ = np.moveaxis(x.reshape((3,) * 6 + (-1,)), site, 0).reshape(
                    3, -1
                )
                ends.append(
                    [
                        [hit(a + j * r * b) for j in pulse.SIGNS]
                        for r in (1, -1j)
                    ]
                )
            stops.append(ends)
        launches.append(stops)
    return np.array(launches)


def contrast(hits):
    return (hits[0] - hits[1]) @ np.array([0.5, -0.5])


def predict(a, b, c):
    # Real and imaginary changes at 480, using only the 288 record.
    return np.array([-3 * a / 8 - 3 * (b + c) / 4, -7 * a / 24 + 7 * b / 12 + c / 4])


def pack(x):
    a = np.asarray(x) * UNIT
    assert np.max(abs(a - np.rint(a))) < 2e-7
    return np.rint(a).astype(int).tolist()


def read():
    chart = json.loads(pulse.OUT.read_bytes())["chart"]
    # Resetting the maximally mixed six-colour register leaves 243
    # equally weighted environment words.
    env = np.flatnonzero(W.WORDS[2] == 0)
    z = np.zeros((729, 243))
    z[env, np.arange(243)] = 1 / np.sqrt(243)
    base = trials(z)
    cases = dict(W.launches())
    blank = trials(cases["dephased"])
    rows = {}
    for name in ("dephased", "outer", "middle", "inner", "even_inner", "diluted_three"):
        hits = base + T * (trials(cases[name]) - blank)
        delta = contrast(hits) - contrast(base)
        abc = np.r_[delta[1, 0, 0], delta[3, 0]]
        rows[name] = dict(
            hits=pack(hits),
            contrast=pack(contrast(hits)),
            at_288=pack(abc),
            predicted=pack(predict(*abc)),
            at_480=pack(delta[3, 1]),
        )
    return dict(
        chart=chart,
        local_wave_sha256=sha256(pulse.OUT.read_bytes()).hexdigest(),
        units_per_one=UNIT,
        source_strength=T,
        sender=290,
        receivers=[288, 480],
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
