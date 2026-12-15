"""Two local quantum answers at H, with a passive first memory."""

import json
from math import log
from pathlib import Path

import numpy as np

from . import joint_answers as j

OUT = Path(__file__).with_suffix(".json")
MIX = j.BASE
RAYS = tuple(j.ray(v) for frame in j.bases() for v in frame)


def carried(x, y, p):
    """Answer one and G just before the second GH, retaining coherence."""
    first = j.flow.pass_gh(j.flow.pass_dg(p, 1, x))
    gh = first.reshape(3, 9, 3, 9).trace(axis1=0, axis2=2)
    memory = gh.reshape((3,) * 4).transpose(1, 0, 3, 2).reshape(9, 9)
    held = memory.reshape((3,) * 4).trace(axis1=1, axis2=3)
    fresh = np.kron(held, MIX)
    g = (memory + fresh) / 2  # GI
    tag = np.kron(j.UNIT, y)
    return (g + np.kron(held, y) + 1j * (tag @ g - g @ tag)) / 2


def output(inside, replacement):
    """Channel from G to the next H, with the stored answer untouched."""
    held = inside.reshape((3,) * 4).trace(axis1=1, axis2=3)
    blank = np.kron(j.UNIT, replacement)
    return (
        inside + np.kron(held, replacement) + 1j * (inside @ blank - blank @ inside)
    ) / 2


def slope(base, drive):
    values, frame = np.linalg.eigh(base)
    if values.min() <= 0:
        raise ValueError("Expected full support")
    return -float(np.diag(frame.conj().T @ drive @ frame).real @ np.log(values))


def survey(replacement):
    """Condition entropy on both launch rays. Compare with the pooled pair."""
    hist, tangent, bottom = [], [], []
    for x in RAYS:
        for y in RAYS:
            lo, hi = (output(carried(x, y, p), replacement) for p in (1 / 6, 1 / 2))
            blank, drive = (hi + lo) / 2, 6 * (hi - lo)
            hist.append(slope(blank, drive))
            tangent.append(drive)
            bottom.append(float(np.linalg.eigvalsh(blank).min()))
    avg = float(np.mean(hist))
    pooled = np.mean(tangent, axis=0)
    return dict(
        minimum_blank_eigenvalue=min(bottom),
        held_slope=avg,
        total_residual=log(2) + avg,
        smallest_individual_residual=log(2) + min(hist),
        average_odd_slope=float(np.trace(j.colour.ODD @ pooled).real),
        largest_single_slope=max(
            float(np.max(abs(pooled.reshape((3,) * 4).trace(axis1=i, axis2=i + 2))))
            for i in (0, 1)
        ),
    )


def report():
    return dict(
        manifest_sha256=j.colour.reg.DIGEST,
        stations=dict(zip(j.colour.HOMES, j.colour.IDS, strict=True)),
        scope="Simulated coherent storage. Mean of 144 conditional entropies per first GH odd probability s.",
        uniform=survey(MIX),
        fixed_zero=survey(RAYS[0]),
        certified_floor=log(2) / 2 - 1 / 3,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
