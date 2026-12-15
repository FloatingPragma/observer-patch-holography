"""Check all arm recipes against ordinary Fisher from explicit joint tables."""

import json
import numpy as np
from . import source_arms as a
from . import source_metric as sm


def joint(forms, t, k, distinct_rate):
    w = 2 / 3 + 4 * t
    base, b = forms
    same = (1 - w) * (base - b / 6)
    distinct = w * (base + b / 12)
    return k * same + distinct_rate * distinct, (1 - k) * same + (
        1 - distinct_rate
    ) * distinct


def direct(two, norm):
    def fisher(m):
        p, grad, _ = sm.jets(m, a.ZERO)
        return grad.T @ (grad / p[:, None])

    return (fisher(two[0]) + fisher(two[1]) - fisher(sum(two))) / (
        sum(two)[:, 0, 0].sum() * norm
    )


def test_posterior_from_one_lottery():
    for _, forms in a.observed():
        for t in (-0.01, 0, 0.005):
            for alpha in (0, 1, 1.5, 2):
                k, distinct_rate = a.disclose(t, a.H, alpha)
                assert 0 < k < distinct_rate < 1
                two = joint(forms, t, k, distinct_rate)
                np.testing.assert_allclose(
                    two, a.families(forms, t, a.H, alpha), atol=2e-10
                )
                np.testing.assert_allclose(
                    sum(two), forms[0] + t * forms[1], atol=2e-10
                )
                np.testing.assert_allclose(
                    direct(two, a.H**2),
                    sm.metric(a.gradients(forms, t, a.H, alpha)),
                    rtol=2e-8,
                    atol=2e-11,
                )
            for k, distinct_rate, norm in ((0.25, 0.625, 1 / 576), (0, 1, 1 / 72)):
                np.testing.assert_allclose(
                    direct(joint(forms, t, k, distinct_rate), norm),
                    sm.metric(a.fixed(forms, t, k, distinct_rate)),
                    rtol=1e-9,
                    atol=2e-11,
                )


def test_reference_and_reversal():
    for _, forms in a.observed():
        rows = a.contrast(forms)
        slopes = [q["slope"] for q in rows]
        np.testing.assert_allclose(
            slopes[2:],
            [slopes[0] + k * (slopes[1] - slopes[0]) for k in (1.5, 2)],
            atol=5e-6,
        )
        assert slopes[0] > 0 > slopes[-1]
        np.testing.assert_allclose(
            sm.scalar(forms, h=a.H, x=a.ZERO), [rows[0]["scalar"], slopes[0]], rtol=2e-8
        )
        np.testing.assert_allclose(
            a.frozen(forms, 0.25, 0.625)["scalar"], rows[0]["scalar"], rtol=2e-8
        )
        zero = sm.scalar(forms, x=a.ZERO)[1]
        for row in a.contrast(forms, h=1e-5):
            np.testing.assert_allclose(
                row["slope"], zero * (1 - 2 * row["fraction"] / 3), rtol=2e-7, atol=5e-6
            )


def test_receipt():
    for item, ref in zip(
        a.report()["panels"], json.loads(a.OUT.read_bytes())["panels"], strict=True
    ):
        for field in ("frozen", "lottery"):
            np.testing.assert_allclose(
                list(item[field].values()), list(ref[field].values()), rtol=1e-7
            )
        for x, y in zip(item["comparisons"], ref["comparisons"], strict=True):
            np.testing.assert_allclose(
                list(x.values()), list(y.values()), rtol=1e-6, atol=1e-6
            )
