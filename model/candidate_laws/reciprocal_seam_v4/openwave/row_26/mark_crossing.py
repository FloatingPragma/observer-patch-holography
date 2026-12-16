"""Recover a sweep quadrature from colour-3 transmissions on a signed E,D pair."""

import json
from pathlib import Path

import numpy as np

from . import mark_dark as dark

OUT = Path(__file__).with_suffix(".json")
A, C = (1 - 1j) / 2, (1 + 1j) / 2
WIDTH = 1 / 80


def fronts(size, d, phase=1):
    """Right-moving sender at 0, launch sites 1..size. Reflect for the other side."""
    if d < 1 or size % 2:
        raise ValueError("require positive wait and even source window")
    pad = d + d % 2 + 2
    base = np.eye(size, dtype=complex)
    free = np.pad(base, ((pad + 1, pad + 1), (0, 0)))
    forced = free.copy()
    for j in range(d):
        site = pad + j
        crossing = forced[site + 1].copy()
        p = j % 2
        for x in (free, forced):
            cells = x[p : len(x) - p].reshape(-1, 2, size)
            cells[:] = A * cells + C * cells[:, ::-1]
        forced[site] = phase * crossing
        forced[site + 1] = 0
    overlap = free.conj().T @ forced
    # A second instrument on unprobed copies, using final populations and
    # coherences at most two sites apart. Pad one zero row to close the last bond.
    tail = free[pad + d :]
    next_site = tail[1:]
    if len(next_site) % 2:
        next_site = np.vstack((next_site, np.zeros(size)))
    pairs = next_site.reshape(-1, 2, size)
    undone = (C * pairs + A * pairs[:, ::-1]).reshape(-1, size)
    correction = (
        tail[:-1].conj().T @ undone[: len(tail) - 1] - tail[1:].conj().T @ tail[1:]
    )
    return (overlap, overlap[::-1, ::-1]), (correction, correction[::-1, ::-1])


def mean(data, left, right):
    return np.vdot(data, left @ data @ right.T)


def combine(size, pilots, correction):
    return 1j * np.eye(size) + (sum(pilots) + sum(correction)) / (1 + 1j)


def read(n, width, d, phase=1):
    full = dark.packet(n, width)
    # The outer six sites on each side are blank. Send from the fifth.
    x = full[5:-5, 5:-5]
    assert np.count_nonzero(full) == np.count_nonzero(x)
    tap = len(full) // 2 - 2
    guide = dark.marks.guide
    _, first = guide.geometry(guide.HORIZON)
    starts = [first - tap + 4, first - tap + len(full) - 5]
    b = np.vdot(x, x).real
    empty = 1 / (1 + b)
    pilots, corrections = fronts(len(x), d, phase)
    short = combine(len(x), pilots, ())
    exact = combine(len(x), pilots, corrections)
    eye = np.eye(len(x))

    def raw(left, right, legs, blank=1):
        value = C ** (d * legs) * (blank + mean(x, left, right)) * empty
        return [float(value.real), float(value.imag)]

    return dict(
        n=n,
        width=width,
        wait=d,
        contact_phase=phase,
        senders=starts,
        receivers=[starts[0] + d, starts[1] - d],
        empty=float(empty),
        single_E=[raw(p, eye, 1) for p in pilots],
        single_D=[raw(eye, p, 1) for p in pilots],
        joint=[raw(p, q, 2) for p in pilots for q in pilots],
        edge_single=[raw(p, eye, 0, 0) for p in corrections]
        + [raw(eye, p, 0, 0) for p in corrections],
        edge_mixed=[raw(p, q, 1, 0) for p in pilots for q in corrections]
        + [raw(q, p, 1, 0) for p in pilots for q in corrections],
        edge_joint=[raw(p, q, 0, 0) for p in corrections for q in corrections],
        front_only=float(n * mean(x, short, short).imag),
        corrected=float(n * mean(x, exact, exact).imag),
        independently_weighed=dark.row(n, width)["signs"],
    )


def report():
    return dict(
        scope="Simulated signed pair. These are raw quadrature means and sweep units, without physical delay calibration.",
        trials=[
            read(160, WIDTH, 12),
            read(160, WIDTH, 40),
            read(960, WIDTH, 60),
            read(960, WIDTH, 160),
            read(960, WIDTH / 2, 60),
            read(160, WIDTH, 12, -1),
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), allow_nan=False, indent=2) + "\n")
