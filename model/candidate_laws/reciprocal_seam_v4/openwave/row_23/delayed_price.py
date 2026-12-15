"""Charge moves at disjoint times, keeping every electric price and return."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import mutual_price as m, threshold_split as t

OUT = Path(__file__).with_suffix(".json")
STOPS = (0, 1, 2, 3, 4, 511, 512, 513)
N = 32768
BINS = (1, 12, 8192, 8193, 8196, 8204)
UNIT = m.b.UNIT


def powers(u):
    """All flight matrices at the registered counts without a frequency fit."""
    rows = np.eye(2)[None]
    while len(rows) < N:
        rows = np.concatenate((rows, u @ rows))
        u = u @ u
    return rows


def ports(ref, arm):
    return np.stack(
        [np.sum(abs(ref + z * arm) ** 2, axis=-1) / 4 for z in (1, -1j)], axis=-1
    )


def trial(f, length):
    # Arm order in chamber is home, B alone, A alone and both at once.
    h = m.chamber(f, length)
    low, high = np.linalg.eigh(h[0])[1].T
    home, second, first, both = [expm(-1j * x) for x in h]
    single = np.stack([first @ low, second @ low])
    flight = powers(home)
    ref = flight @ (home @ home @ low)
    arm = flight @ single[0] @ second.T
    raw = ports(ref, arm)
    # The middle line comparison is applied to both paths with its answer
    # unread. Path interference requires a matching result on the two paths.
    # On the home path the last operation is home, on the other path second.
    dephased = sum(
        ports(
            (flight[list(STOPS)] @ (home @ low) @ v)[:, None] * (home @ v),
            (flight[list(STOPS)] @ single[0] @ v)[:, None] * (second @ v),
        )
        for v in (low, high)
    )
    scans = []
    for k in BINS:
        wave = np.exp(2j * np.pi * k * np.arange(N) / N)
        weights = 1 + np.stack([wave.real, -wave.real, wave.imag, -wave.imag])
        scans.append(m.b.rates(weights @ raw / N))
    return dict(
        field=f,
        overlap=length,
        excited=m.b.rates(abs(single @ high) ** 2),
        single=m.b.rates(ports(home @ low, single)),
        together=m.b.rates(ports(home @ low, both @ low)),
        separated=m.b.rates(raw[list(STOPS)]),
        upper=m.b.rates(abs(arm[list(STOPS)] @ high) ** 2),
        unread=m.b.rates(dephased),
        scan=scans,
    )


def report():
    chart, edges = m.b.wiring()
    return dict(
        chart=chart,
        path=m.b.PATH,
        priority=[edges[k] for k in m.b.EDGES],
        clock_sha256=sha256(t.GAP.read_bytes()).hexdigest(),
        stops=STOPS,
        counts=N,
        bins=BINS,
        scale=UNIT,
        trials=[trial(f, length) for f, length in product((0, -1), m.ROUTES)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
