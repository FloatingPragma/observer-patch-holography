"""Shared and independent colours test a timelike return on the signed guides."""

import json
from math import pi
from pathlib import Path
import numpy as np

from . import mark_echo, signed_marks as marks

OUT = Path(__file__).with_suffix(".json")


def layer(x, offset, backward=False, contact=1):
    """One matching on arrays indexed by shot, location of 2, location of 3."""
    n = x.shape[1]
    i = np.arange(offset, n - 1, 2)
    j = i + 1
    left, right = x[:, i, j], x[:, j, i]
    a = (1 + 1j if backward else 1 - 1j) / 2
    c = 1 - a
    for y in (x, x.swapaxes(1, 2)):
        v, w = y[:, offset : n - offset : 2], y[:, offset + 1 : n - offset : 2]
        v[:], w[:] = a * v + c * w, c * v + a * w
    # Both marks on one active bond turn together, never into double occupancy.
    x[:, i, i] = x[:, j, j] = 0
    phase = np.conj(contact) if backward else contact
    x[:, i, j], x[:, j, i] = (
        phase * (a * left + c * right),
        phase * (c * left + a * right),
    )


def arm(path, half, shape, contact=1, *, shared=False):
    """One path's two-time matrix between every pair of launch terms."""
    k = int(max(abs(shape)))
    size, tap = marks.guide.geometry(2 * half + k + 1)
    start = np.zeros((size, 2), complex)
    start[tap : tap + 4] = marks.guide.PILOTS
    midpoint = []
    vacuum = []
    for backward in (False, True):
        # The early arm starts at -half; the late bra propagates back from +half.
        signed = (half if backward else -half) - shape
        base = {0: start}
        for t in range(1, half + k + 1):
            u = t if backward else -t
            base[u] = mark_echo.sweep(base[u - np.sign(u)], reverse=not backward)
        single = np.stack([base[t][:, path] for t in signed])
        x = single[:, :, None] * start[:, path]
        if shared:
            # A tap either removes the existing 2 or leaves a pair of indistinguishable 2s.
            vacuum.append(single @ start[:, path])
            x = (x + x.swapaxes(1, 2)) / np.sqrt(2)
        diag = np.arange(size)
        x[:, diag, diag] = 0
        for _ in range(half):
            for offset in (1, 0) if backward else (0, 1):
                layer(x, offset, backward, contact)
        midpoint.append(x.reshape(len(shape), -1))
    answer = midpoint[1].conj() @ midpoint[0].T
    if shared:
        answer += np.outer(vacuum[1].conj(), vacuum[0])
    return answer


def response(n, width, half, contact=1, *, shared=False):
    indices, g = marks.shape(width, n)
    select = np.flatnonzero(g)
    shape = indices[select] - indices[len(g) // 2]
    g = g[select]
    assert half > max(abs(shape))
    if shared and contact != 1:
        raise ValueError("The 23 phase control uses a distinct probe colour")
    pair = arm(0, half, shape, contact, shared=shared) * arm(
        1, half, shape, contact, shared=shared
    )
    loaded = pi * (g @ pair @ g)
    blank = marks.blank()[2 * half]
    stops, p = marks.trials(width, n)
    m = marks.ORIGIN + stops / n
    energy = pi / n * (m @ marks.read(n, p["blank_chance"], p["agree"]))
    norm = 1 / p["blank_chance"] - 1
    radius = 2 * half / n
    a, b = (1 - radius) / 2, (1 + radius) / 2
    slope = 4 * n * n * a * b * (loaded - norm * blank).imag
    return dict(
        n=n,
        width=width,
        radius=radius,
        early=a,
        late=b,
        lag=2 * half,
        energy=energy,
        blank_imag=blank.imag,
        occupied_imag=loaded.imag,
        tail_slope=slope,
        per_mass=2 * (1 - radius**2) / radius**3,
        unit_imag=(blank + loaded).imag / (1 + norm),
        norm=norm,
    )


def report():
    return dict(
        settings="One signed E,D channel, trials with 3 and shared trials with 2.",
        shared=[
            response(n, 1 / 80, half, shared=True)
            for n, half in ((160, 20), (160, 30), (960, 16))
        ],
        trials=[
            response(n, 1 / 80, half) for n, half in ((160, 20), (160, 30), (960, 16))
        ],
        changed_contact=response(160, 1 / 80, 20, 1j),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2))
