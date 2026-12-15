"""Separate GH transfer on its two visits from interference between those visits."""

import json
from itertools import combinations_with_replacement
from math import asin, hypot, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ..row_26 import spot_metric as s

OUT = Path(__file__).with_suffix(".json")
D, G, H, PORT_I = (s.NAMES.index(k) for k in "DGHI")
PANELS = ((4, 0), (4, 6), (5, 0), (5, 3))
NAMES = ("D3", "G4", "H5", "G5", "I6", "G9", "H9", "H10", "flip_H10", "hit_G10")
SHORT = 0.75


def frequency(tag, j):
    k = {4: 1, 5: 4}[tag]
    return hypot(s.RATE, k * (2 * j + k) / 216)


def chance(tag, j, length):
    w = frequency(tag, j)
    return (s.RATE * sin(w * length) / w) ** 2


def duration(tag, j, p):
    w = frequency(tag, j)
    return asin(sqrt(p) * w / s.RATE) / w


def terminal(guide, u, length):
    """Vary the last exposure only, including the price on inactive links."""
    (link,) = guide.layers[4]
    assert s.PAIRS[link] == "GH"
    swap = guide.swaps[link]
    val = np.full(len(swap), -s.RATE)
    turn = csr_matrix((val, (np.arange(len(swap)), swap)))
    generator = diags(guide.electric + s.RATE) + turn
    return expm_multiply((-1j * length) * generator, u)


def rates(tag, j, x=s.CENTRE):
    """Launch sign sectors, exposures 1 and 3/4. All rates per initial trial."""
    a = s.feature(x) @ s.settings()
    a /= np.linalg.norm(a)
    bank = np.zeros((2, 2, len(NAMES)))
    for g, h in combinations_with_replacement((1, 2, 3), 2):
        guide = s.chart(g, h, tag, j)
        left, loc = s.starts(guide, tag, g, h)
        right = s.starts(guide, tag, h, g)[0]
        even = (left + right) @ a / (2 if g == h else sqrt(2))
        odd = (left - right) @ a / sqrt(2)
        u = np.column_stack((even / sqrt(6), odd / sqrt(3)))

        def seen(site, launches):
            return (abs(launches[loc == site]) ** 2).sum(axis=0)

        for cut in range(1, 5):
            u = s.evolve_step(guide, guide.layers[cut], u)
            if cut in (2, 3):
                bank[:, :, cut - 2] += seen(D if cut == 2 else G, u)
        bank[:, :, 2] += seen(H, u)
        bank[:, :, 3] += seen(G, u)
        # Retain the two histories separately until the second appointment.
        hit = (loc == H)[:, None]
        paths = np.hstack((hit * u, (~hit) * u))
        for cut in range(5, 9):
            paths = s.evolve_step(guide, guide.layers[cut % 5], paths)
            if cut == 5:
                bank[:, :, 4] += seen(PORT_I, paths[:, :2] + paths[:, 2:])
        yes, no = np.hsplit(paths, 2)
        assert np.max(abs(yes[loc != H])) < 1e-14 and np.max(abs(no[loc == H])) < 1e-14
        bank[:, :, 5] += seen(G, no)
        bank[:, :, 6] += seen(H, yes)
        for i, length in enumerate((1.0, SHORT)):
            y, n = np.hsplit(terminal(guide, paths, length), 2)
            bank[i, :, 7] += seen(H, n + y)
            bank[i, :, 8] += seen(H, n - y)
            bank[i, :, 9] += seen(G, y)
    return bank


def infer(r):
    d3, g4, h5, g5, i6, g9, h9, h10, flip, hit = r
    gap = g9 - h9
    return dict(
        dg=g4 / d3,
        first=h5 / g4,
        gi=i6 / g5,
        gap=gap,
        second=((h10 + flip) / 2 - h9) / gap if abs(gap) > 1e-12 else None,
        interference=(h10 - flip) / 2,
        recorded=hit / h5,
    )


def report():
    cases = []
    for tag, j in PANELS:
        bank = rates(tag, j)
        even, odd = bank[0]
        de, do = (infer(x)["gap"] for x in (even, odd))
        mixtures = [1 / 6, 1 / 3, 1 / 2]
        if de * do < 0:
            mixtures.append(-de / (do - de))
        trials = []
        for p in mixtures:
            native, control = (1 - p) * bank[:, 0] + p * bank[:, 1]
            trials.append(
                dict(
                    initial_odd=p,
                    unmarked_s=(p + 1 / 3) / 2,
                    native=infer(native),
                    short=infer(control),
                )
            )
        cases.append(dict(tag=tag, j=j, sign_rates=bank.tolist(), trials=trials))
    return dict(
        scope="Continuing visit counts. Only the final 3/4 exposure is a changed-duration control. No elapsed time calibration.",
        manifest_sha256=s.reg.DIGEST,
        names=NAMES,
        ordering="exposure (1, 3/4), initial sign (even, odd), names",
        centre=s.CENTRE.tolist(),
        panels=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
