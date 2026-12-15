"""Check the universal certificate and a four-answer report by direct joint counting."""

import json

import numpy as np

from . import all_labels as proof


def test_enclosures():
    assert proof.report() == json.loads(proof.OUT.read_text())


def test_joint_labels():
    data = proof.fixed.mg.source.read()
    _, grad, _ = proof.fixed.mg.sb.filters(data, "0")
    grad = grad.astype(float)
    channel = np.array([[4, 3, 2, 1], [1, 2, 3, 4]]) / 10
    step = 1e-16
    for entry in data["panels"]:
        lo, hi = np.array(entry["frequencies"], float)
        base, diff = (lo + hi) / 2, 6 * (hi - lo)
        p = base[0]
        u = diff[0] / p
        a = (grad @ diff - (grad @ base) * u) / p
        for b in (3, 12):
            q, e = 6 - b, b * 6
            offsets = np.array([-1 / 6, 1 / b])
            prior = np.array([6, b]) / (6 + b)
            weights = prior @ channel
            z = ((prior * offsets) @ channel / weights)[:, None]
            nu = weights * z[:, 0] ** 2
            cond = base + offsets[:, None, None] * diff
            joint = np.einsum(
                "ijk,il,i->jlk", cond, channel, prior * (1 + 1j * step * e * offsets)
            )
            posterior = joint / joint.sum(1, keepdims=True)
            # Differentiate the quotient at the reference focus.
            df = (grad @ joint.reshape(14, -1)).reshape(3, 4, 9)
            df = (df - df.sum(1, keepdims=True) * posterior[0]) / joint[0].sum(0)
            observed = np.einsum(
                "ilk,jlk,lk->ij", df, df, joint[0].sum(0) / posterior[0]
            )
            n = 1 / (1 + z * u)
            h = n * n * (2 * q - 3 * u + (q * u - 2 * u * u - e) * z)
            for actual, coeff in [(observed.real, n), (observed.imag / step, h)]:
                expected = (a * p * (nu @ coeff)) @ a.T
                np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-15)
