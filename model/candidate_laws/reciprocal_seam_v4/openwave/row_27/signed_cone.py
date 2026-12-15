"""Colour-3 response on the compact signed launch and a coherent routing bound."""

import json
from math import asin, atan, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import mark_echo as source
from ..row_28 import guide_current as guide

OUT = Path(__file__).with_suffix(".json")
LAGS = 4


def responses(profile):
    """Compress X3(f,l) X3(f,0) to the sector with one 2 and no 3."""
    size, first = guide.geometry(LAGS)
    f = np.pad(profile, (first, first))
    one = np.eye(size, dtype=complex)
    # Position of colour 2, position of colour 3, launch position of 2.
    both = one[:, None, :] * (1 - one[:, :, None]) * f[None, :, None]
    for step in range(2 * LAGS):
        for i in range(step % 2, size - 1, 2):
            swap = np.arange(size)
            swap[i : i + 2] = (i + 1, i)
            one = (one + 1j * one[swap]) / (1 + 1j)
            both = (both + 1j * both[swap][:, swap]) / (1 + 1j)
        if step % 2:
            yield f @ one @ f, one.conj().T @ np.einsum("j,ijk->ik", f, both)


def taps(packet, origin):
    """The pulse is entangled across E,D. Contract the two operators together."""
    size, first = guide.geometry(LAGS)
    region = slice(origin - first, origin - first + size)
    b = np.vdot(packet, packet).real
    blank, change = [], []
    for pair in zip(responses(guide.E), responses(guide.D), strict=True):
        local = []
        base = 1
        for a, block in pair:
            base *= a
            whole = a * np.eye(len(packet))
            whole[region, region] = block
            local.append(whole)
        blank.append(base)
        change.append(np.vdot(packet, local[0] @ packet @ local[1].T) - base * b)
    return np.array(blank), np.array(change)


def limit(d, load):
    """Uniform event bound. load = t max_j b_j w_j before normalization."""
    return sin(min(pi / 2, 2 * d * atan(sqrt(load)))) ** 2


def dark(k, d, marked):
    """Control, dark probability conditional on number of occupied pairs."""
    return sin(2 * d * asin(sqrt(marked / k))) ** 2


def report():
    centre, origin, pulse, price = source.packet()
    b = float(np.vdot(pulse, pulse).real)
    blank, delta = taps(pulse, origin)
    n = source.N
    k = n**4
    return dict(
        scope="Prepared guides at the central sweep. No identification of proper time.",
        sweeps=n,
        centre=centre,
        width=source.WIDTH,
        b=b,
        M=float(price),
        lag_sweeps=list(range(1, LAGS + 1)),
        blank=guide.real_array(blank),
        slope=guide.real_array(delta),
        front_at_unit_load=(-2 * (blank + delta / (1 + b)).imag).tolist(),
        pairs=k,
        maximum_event_shift_t1_dN=limit(n, b / k),
        control=[
            dict(
                pairs=j,
                queries=d,
                dark_slope=b * dark(j, d, 1),
                upper_slope=4 * d * d * b / j,
            )
            for j, d in ((64, 1), (64, 4), (k, n))
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
