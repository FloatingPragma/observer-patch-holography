"""Exact early response on six holders. All source differences are per unit mixture."""

import json
import numpy as np

from . import one_visit, response_action as r

DEN = 36
RAW = 12 * 3**2 * DEN
ORDER = (1, 3, 0, 2, 4)


def launches():
    # Unnormalized integer columns. Each column has definite colour counts.
    words = np.eye(729)[:, 3 ** np.arange(5, -1, -1)]
    yield "dephased", words
    ring = words[:, r.six.RING]
    for k, name in enumerate(("outer", "middle", "inner"), 1):
        yield name, ring - np.roll(ring, k, axis=1)
    yield "even_inner", ring + np.roll(ring, 3, axis=1)
    z = np.zeros((729, 25), complex)
    z[:, 0] = one_visit.three()
    z[0, 1:] = 1
    yield "diluted_three", z


def signs(z, op):
    y = z.reshape((3,) * 6 + (-1,))
    return np.stack(
        [
            np.moveaxis(np.tensordot(op, y, axes=(1, j)), 0, j).reshape(z.shape)
            for j in range(6)
        ],
        axis=1,
    )


def readings(z):
    # Each reflection is multiplied by three. All nine flat rays differ
    # by common diagonal rephasings that leave the preparation invariant.
    # Products after ten dyadic turns have denominator at most 2^20.
    # Even after scaling by RAW, the integer numerators fit binary64.
    scale = DEN / np.vdot(z, z).real
    assert scale == int(scale)
    for layer in (ORDER[:2], ORDER[2:]):
        # Equality in Hilbert-Schmidt Cauchy checks stationarity.
        x = z.conj().T @ r.wall.turn(z, layer)
        a = z.conj().T @ z
        assert np.vdot(x, x) == np.vdot(a, a)
    ops = [(1, 6 * np.outer(v, v) - 3 * np.eye(3)) for v in np.eye(3)]
    ops.append((9, 2 * np.ones((3, 3)) - 3 * np.eye(3)))
    h = np.zeros((3, 6, 6))
    for weight, op in ops:
        v, probes = z, signs(z, op)
        for t in range(3):
            h[t] += (
                scale
                * weight
                * np.einsum("xia,xja->ij", signs(v, op).conj(), probes).real
            )
            if t < 2:
                v = r.wall.turn(v, ORDER)
                probes = r.wall.turn(probes, ORDER)
    # Compare the individual equal-time readings against all five odd effects.
    p = []
    for j, perm in enumerate(r.six.SWAP):
        d = z - z[perm]
        p.append(scale * np.vdot(d, d).real / 4)
        assert 3 * h[0, j, j + 1] == 108 * (DEN - 2 * p[-1])
    return h, np.array(p)


def test_inverse_and_ambiguity():
    data = json.loads(r.OUT.read_bytes())
    assert 1 / 729 - 1 / (128 * 6) > 0
    runs = {name: readings(z) for name, z in launches()}
    ref, prior = runs["dephased"]
    for index, name in enumerate(data["order"][1:], 1):
        h, p = runs[name]
        diff = h - ref
        raw = np.array(data["ab_signed_means_and_slopes"][index])
        np.testing.assert_allclose(diff / RAW, raw[:3], atol=1e-13, rtol=0)
        # In units 16*RAW the symmetrized moments at the needed entries
        # equal 9 times the corresponding directed sums by reflection.
        f = 9 * r.R @ diff @ r.R.T
        assert f[0, 0, 1] == f[0, 1, 0]
        x, y, z = f[0, 0, 0], f[0, 0, 1], f[1, 1, 1]
        np.testing.assert_array_equal(
            [32 * z - 20 * y, 8 * y - 32 * z, -12 * x], 9 * 16 * 108 * (p - prior)[:3]
        )

    # D and E share every adjacent odd reading. Their lag-one response
    # already differs at the middle mirror pair.
    d, pd = runs["diluted_three"]
    e, pe = runs["even_inner"]
    np.testing.assert_array_equal(pd, pe)
    assert 9 * (r.R @ (d - e)[1] @ r.R.T)[1, 1] * 32 == 3 * 16 * RAW

    middle, pm = runs["middle"]
    outer, po = runs["outer"]
    h = d - e + 4 * (middle - outer)
    delta = pd - pe + 4 * (pm - po)
    np.testing.assert_array_equal(delta, [-12, 12, 0, 12, -12])
    # Divide by 5 to turn these sums into differences of two mixtures.
    assert 45 * h[0, 0, 1] == 2 * 5 * RAW
    folded = r.R @ h @ r.R.T
    assert not folded[:2].any()
    assert 9 * folded[2, 2, 2] * 256 == 9 * 16 * 5 * RAW
