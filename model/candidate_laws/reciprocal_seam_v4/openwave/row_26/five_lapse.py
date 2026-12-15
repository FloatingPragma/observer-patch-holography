"""Static contact profiles versus end tags on the five-holder occupied guide."""

import json
from math import pi
from pathlib import Path

import numpy as np

from . import five_arrival as guide

OUT = Path(__file__).with_suffix(".json")
VISITS = guide.m.VISITS
UNIT = 10**11
STOPS = (1, 8, 512)


def powers():
    """F, F², F⁴, ... from the actual serial visits, with common phase removed."""
    u = np.eye(243)
    for j in VISITS:
        u = (u + 1j * u[guide.SWAPS[j]]) / (1 + 1j)
    result = []
    while 2 ** len(result) < STOPS[-1]:
        result.append(u)
        u = u @ u
    return result


def instruments(g):
    """Incoming common-basis match, and repeat at the left holder on another copy."""
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    turn = np.cos(g) * np.eye(9) + 1j * np.sin(g) * swap
    a = np.arange(3)
    bases = [np.eye(3)] + [
        np.exp(2j * pi * (k * a[:, None] ** 2 + np.outer(a, a)) / 3) / np.sqrt(3)
        for k in range(3)
    ]
    match, repeat = np.zeros((2, 9, 9), complex)
    for basis in bases:
        for ray in basis.T:
            proj = np.outer(ray, ray.conj())
            left = np.kron(proj, np.eye(3))
            match += np.kron(proj, proj) / 4
            repeat += left @ turn.conj().T @ left @ turn @ left / 4
    return np.array([match, repeat])


def trial(x):
    """Unconditional end success-and-match and the seven separate repeat rates."""

    def odd(j):
        return (1 - np.trace(x[guide.SWAPS[j]]).real) / 2

    detectors = instruments(pi / 4)
    rates = []
    for t, j in enumerate((VISITS * 2)[:7]):
        reduced = np.moveaxis(
            x.reshape((3,) * 10), [j, j + 1, j + 5, j + 6], [0, 1, 5, 6]
        )
        pair = reduced.reshape(9, 27, 9, 27).trace(axis1=1, axis2=3)
        rates.append(np.einsum("kij,ji->k", detectors, pair).real)
        s = guide.SWAPS[j]
        h = x + 1j * x[s]
        x = (h - 1j * h[:, s]) / 2
        if t == 0:
            # Seven-visit end effects of five_ends.md after 12, before 01.
            flag = ((3 - odd(1)) + 2 * (3 - odd(2))) / (8 * 27)
    return (
        np.rint(UNIT * np.r_[flag, np.array(rates).T[::-1].ravel()])
        .astype(int)
        .tolist()
    )


def readings(row):
    flag, *r = np.array(row) / UNIT
    p = 3 - 4 * np.array(r[:7])
    return np.array(
        [
            9 - 216 * flag,
            p @ [1, 0, -1, 1, 0, 0, 2],
            p @ [1, 0.5, 0.5, 1, 0, 0, 0],
            (p[1] + p[2]) / 2,
        ]
    )


def report():
    vs = powers()
    records = {}
    for name, x in guide.inputs():
        if name not in ("reference", "sum", "difference", "dephased"):
            continue
        rows = {"1": trial(x)}
        for k, v in enumerate(vs, 1):
            x = (x + v @ x @ v.conj().T) / 2
            if 2**k in STOPS:
                rows[str(2**k)] = trial(x)
        records[name] = rows
    return dict(
        holders=list(guide.m.SITES),
        visits=list(VISITS),
        scale=UNIT,
        columns=[
            "end_flag_7",
            *[f"repeat_{n}" for n in range(1, 8)],
            *[f"pair_match_{n}" for n in range(1, 8)],
        ],
        mean_over_first_sweeps=records,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
