"""Read the signed source coherence with one terminal charge and a gap comparison."""

from math import cos, hypot, sin, sqrt

import numpy as np

from ...research.contact_price import release
from ...research.free_records.box import cli
from ..local_energy import binding, branch
from . import gap


def quadratures(v, mask):
    # Response to N + z P on four fresh preparations. No conditioning.
    arms = v[mask] @ np.array([[1, 1, 1, 1], [1, -1, -1j, 1j]]) / sqrt(2)
    p = (abs(arms) ** 2).sum(axis=0)
    return p.tolist(), ((p[::2] - p[1::2]) / 2).tolist()


def predict(g, chi, extra=0):
    d = (9 * chi + extra) / 2
    w = hypot(g, d)
    s = sin(w) / w
    return (g * s) ** 2, [2 * g * d * s * s / 9, 2 * g * cos(w) * s / 9]


def read(mounted=False):
    info = binding.apparatus(mounted)
    gap.wiring(info)
    cal = branch.read(mounted)
    g, chi = cal["g"], cal["chi"]
    p, z = predict(g, chi)
    all_words = release.setup()
    words, stride, codes, cuts, _, launch = all_words
    # First contacts relative to occupied order on each branch.
    layers = []
    for length in (0, *gap.LENGTHS):
        sites = [*range(347 - length, 353 - length), *range(353, 357)]
        layer = []
        for k in info["layers"][0]:
            assert (k in sites) == (k + 1 in sites)
            if k in sites:
                layer.append(sites.index(k))
        layers.append(sorted(layer))
    assert layers == [[1, 3, 6, 8]] * 3
    data = words, stride, codes, cuts
    mask = words[:, 9] == 5
    square = cuts[:, 5] ** 2
    base = launch * np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    outcomes = []
    for length in (0, *gap.LENGTHS):
        v = base * np.exp(-1j * length * square / 108)[:, None]
        for k in layers[0]:
            a, b, swap = release.block(k, release.RATE, *data)
            assert np.array_equal(square, square[swap])
            v = a * v + (b * v)[swap]
        if not length:
            packed = v.copy()
            v0 = packed.copy()
        q, r = quadratures(v, mask)
        joint, rz = quadratures((packed - v) / 2, mask)
        np.testing.assert_allclose(r, z, atol=1e-12, rtol=0)
        expected = np.array(z) * sin(length * chi / 2) ** 2
        np.testing.assert_allclose(rz, expected, atol=1e-12, rtol=0)
        outcomes.append(
            dict(
                gap=length, lower=q, contrast=r, lower_and_odd=joint, joint_contrast=rz
            )
        )
    for value in (1, 4, 16):
        _, seen = quadratures(v0, mask & (square == value))
        np.testing.assert_allclose(
            seen, z if value == 1 else [0, 0], atol=1e-12, rtol=0
        )
    # Transfer control uses the 0 to +3 write with a sharp initial L,U.
    sharp = branch.price.pulse(5, 4, 0, edge=tuple(info["sites"][355:357]))[0]
    assert abs(sharp - p) < 1e-12
    err = 1e-5
    lower, upper = cal["intervals"]["g"]
    a, b = cal["intervals"]["chi"]
    x = outcomes[0]["contrast"][0]
    period = [
        9 * lower * (x - err) / (sharp + err) - 9 * b,
        9 * upper * (x + err) / (sharp - err) - 9 * a,
    ]
    assert period[0] < 0 < period[1] and max(map(abs, period)) < 0.00018
    return dict(
        manifest=info["manifest_sha256"],
        level1=cal["manifest"],
        pair=info["sites"][355:357],
        indices=layers[0],
        sharp=sharp,
        predicted=z,
        trials=outcomes,
        probability_error=err,
        residual_interval=period,
        extra_centiradian=predict(g, chi, 0.01)[1],
    )


if __name__ == "__main__":
    cli(read, __file__)
