"""Compare a conditional ruler with the two timing budgets."""

import json
from math import log, sqrt, pi

import numpy as np
from scipy.stats import chi2

from ..unison_reply import packet
from ..unison_spindle import spacing
from ..unison_thread.one_write import scale
from . import acquire, signal_pair


def report():
    grid = np.linspace(0, 2, 3 * spacing.COUNT + 1)
    ref = 144
    if abs(grid[ref] - 1 / 9) > 1e-14:
        raise ValueError("reference missing")
    inputs = {}
    blocks = []
    with np.load(acquire.DATA, allow_pickle=False) as f:
        for key, which, seed, s, _ in acquire.cases():
            if s or which != "relay":
                continue
            i, t, h = packet.unpack(f, key)
            if len(h) < 2:
                continue
            mesh, gain, pulse, force, winding = scale.calibrated(i, t)
            alt, check = scale.independent(i, t)
            np.testing.assert_array_equal(gain, alt)
            inputs[str(seed)] = len(winding)
            for b in spacing.curves(mesh, pulse, force, winding, t["rate"][1], grid):
                size, m, y, u, speed = b
                col = 0 if size == 3 else 2
                np.testing.assert_allclose(
                    u[ref] * np.exp(1j * m / 18),
                    check[:, col] + 1j * check[:, col + 1],
                    atol=1e-10,
                    rtol=0,
                )
                blocks.append(b)
    keep = np.ones(len(blocks[0][1]), bool)
    stat = spacing.loss(blocks, keep, ref, 1 / 18)
    dof = 4 * sum(inputs.values())
    nominal = (sum(np.sum(abs(y) ** 2) for _, _, y, _, _ in blocks) / 3 - stat) / 2
    scores, angles, cp, ca = spacing.likelihood(blocks, keep)
    best = int(scores.argmax())
    for pos in [ref, 0, best, len(grid) - 1]:
        direct = spacing.loss(blocks, keep, pos, angles[pos] * 2 * pi / spacing.PHASES)
        if abs(scores[pos] - nominal - (stat - direct) / 2) > 1e-8:
            raise ArithmeticError("likelihood")
    margin = (
        cp * grid[1] ** 2 + ca * (2 * pi / spacing.PHASES) ** 2
    ) / 8 + spacing.MARGIN
    gap = nominal - np.maximum(scores[1:], scores[:-1]) - margin
    alive = gap <= log(100)
    starts = np.flatnonzero(alive & ~np.r_[False, alive[:-1]])
    ends = np.flatnonzero(alive & ~np.r_[alive[1:], False]) + 1
    sections = [
        [float(grid[a]), float(grid[b])] for a, b in zip(starts, ends, strict=True)
    ]
    r2p = 3 * sqrt(3) * 20 / (16 * pi) * 2 / 9
    floor = sqrt(r2p / sections[-1][1])
    chart = signal_pair.report()["chart"]
    routes = {}
    for k in ("direct", "via_19"):
        product = r2p * chart[k] ** 2
        routes[k] = dict(
            periods=floor * chart[k],
            need_p=product,
            early_need_p=product / 4,
            advantage_one=float(np.min(gap[grid[1:] >= product])),
            advantage_two=float(np.min(gap[grid[1:] >= product / 4])),
        )
    return dict(
        receipt=packet.digest(acquire.BOOK),
        controls=packet.digest(signal_pair.BOOK),
        seeds=inputs,
        components=dof,
        chi2=stat,
        upper=float(chi2.sf(stat, dof)),
        intervals=sections,
        best=float(grid[best]),
        margin=margin,
        radius_floor=floor,
        routes=routes,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
