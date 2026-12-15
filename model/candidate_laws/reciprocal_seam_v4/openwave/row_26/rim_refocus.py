"""Calibrate once at C12, then hold each launch fixed across the GH change."""

from itertools import product
import json
from pathlib import Path
import numpy as np
from . import rim_shift as r

OUT = Path(__file__).with_suffix(".json")
DIALS = (1 / 6, 1 / 3, 1 / 2)


def arms():
    """Five alternative starts in each of two polarizations."""
    a = np.zeros((len(r.words()), 10, 9), complex)
    for i, site in enumerate(r.m.INDEX):
        for tag in (1, 2):
            w = np.zeros((9, 9), int)
            w[:, site] = tag
            w[:, 6:8] = list(product(range(3), repeat=2))
            a[r.indices(w), i + 5 * (tag - 1), np.arange(9)] = 1
    return a


def reading(u, p):
    w = r.words().copy()
    w = w[w[:, 2] == 1]
    left = u[r.indices(w), :5, :]
    w[:, 2] = 2
    # Reference begins at A.
    right = u[r.indices(w), 5, :]
    return np.einsum("xai,xj,ij->a", left, right.conj(), r.operator(p), optimize=True)


def tune(k, common):
    """The in-phase setting and a second held setting with matched fractional drift."""
    low, ref, high = k
    slope = 3 * (high - low) / ref
    phase = np.zeros(5)
    if common:
        phase[1:] = (slope[1:].real - slope[0].real) / slope[1:].imag
    factor = (1 + 1j * phase) / ref
    xyz = r.POSITIONS
    inv = np.linalg.inv(np.column_stack((np.ones(5), xyz, (xyz**2).sum(1))))
    desired = np.vstack(
        [r.m.CENTRE + d * t for t in (0.02, 0.04) for d in r.DIRECTIONS]
    )
    a = np.array([r.m.feature(x) @ inv for x in desired]) * factor
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    # Send finite dyadic settings and normalize at the transmitter.
    return np.rint(r.SCALE * np.stack([a.real, a.imag], axis=1)).astype(int)


def decoded(q):
    a = q[:, 0] + 1j * q[:, 1]
    return a / np.linalg.norm(a, axis=1, keepdims=True)


def table(k, launch):
    channel = (k * launch[:, None, :]).real
    gain = channel.sum(-1)
    assert gain.min() > 0.01
    weights = channel / gain[:, :, None]
    points = weights @ r.POSITIONS
    pairs = weights @ r.D2 @ weights.transpose(0, 2, 1)
    auto = np.diagonal(pairs, axis1=1, axis2=2)
    b = gain[:, 0] / (gain[:, 0] + gain[:, 2])
    movement = np.linalg.norm(points[:, 0] - points[:, 2], axis=1)
    mixture = auto[:, 1] - b * auto[:, 0] - (1 - b) * auto[:, 2]
    error = mixture - 2 * b * (1 - b) * movement**2
    rows = []
    for i, p in enumerate(DIALS):

        def tetra(row):
            vol, area = r.tetra(row)
            return dict(volume=vol, area=area, fixed_volume_shape=area / vol ** (2 / 3))

        rows.append(
            dict(
                odd=p,
                idle=gain[:, i].tolist(),
                flip=(gain[:, i, None] - 2 * channel[:, i]).tolist(),
                self_squares=auto[:, i].tolist(),
                inner=tetra(points[:5, i]),
                outer=tetra(points[5:, i]),
            )
        )
    return dict(
        settings=rows,
        end_to_end=movement.tolist(),
        mixing=b.tolist(),
        identity_error=float(abs(error).max()),
    )


def report():
    u = r.step(arms(), 1, 12)
    k = np.array([reading(u, p) for p in DIALS])
    programs = {}
    for mode in ("in_phase", "equal_gain"):
        q = tune(k, mode == "equal_gain")
        programs[mode] = dict(launches=q.tolist(), **table(k, decoded(q)))
    return dict(
        manifest_sha256=r.m.reg.DIGEST,
        scope="Prepared cut-one questions. Receiver C at twelve. Independent radii.",
        scale=r.SCALE,
        order=[3, 2, 0, 4, 1],
        reference="A",
        support=r.m.SUPPORT,
        source_odd=DIALS,
        real=k.real.tolist(),
        imag=k.imag.tolist(),
        programs=programs,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
