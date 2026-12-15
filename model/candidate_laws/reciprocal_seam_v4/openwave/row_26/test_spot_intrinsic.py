"""Compute scalar curvature directly from the Fisher metric and its connection."""

import numpy as np
import pytest

from . import spot_metric as sm


def intrinsic(forms, h):
    # Real chart variables. The imaginary component carries the s variation.
    def g(x):
        v = sm.feature(x)
        p = v @ forms @ v
        a = 2 * forms @ v
        d = a[:, 1:4] + 2 * np.outer(a[:, 4], x)
        total = p.sum()
        return (d.T @ (d / p[:, None]) - np.outer(d.sum(0), d.sum(0)) / total) / total

    def grad(fn, x):
        return np.array(
            [
                (8 * (fn(x + u) - fn(x - u)) - fn(x + 2 * u) + fn(x - 2 * u)) / (12 * h)
                for u in h * np.eye(3)
            ]
        )

    def connection(x):
        d = grad(g, x)
        return (
            np.einsum(
                "il,jkl->ijk",
                np.linalg.inv(g(x)),
                d + d.transpose(1, 0, 2) - d.transpose(1, 2, 0),
            )
            / 2
        )

    x = sm.CENTRE
    a, d = connection(x), grad(connection, x)
    ricci = (
        np.einsum("iijk->jk", d)
        - np.einsum("kiji->jk", d)
        + np.einsum("iil,ljk->jk", a, a)
        - np.einsum("ikl,lij->jk", a, a)
    )
    return np.sum(np.linalg.inv(g(x)) * ricci)


@pytest.mark.parametrize("tag", [4, 5])
def test_scalar_and_fixed_volume_area_signs(tag):
    for t, panel in sm.panels(tag, 0, [13, 16]).items():
        target = sm.views(panel)
        full = panel[0] + 1j * 1e-12 * panel[1]
        merged = full.copy()
        merged[0] += merged[5]
        for name, forms in [("full", full), ("merged", np.delete(merged, 5, axis=0))]:
            for h in (0.0003, 0.0002):
                r = intrinsic(forms, h)
                assert r.real == pytest.approx(target[name]["scalar"], abs=0.0002)
                slope = r.imag / 1e-12
                assert slope == pytest.approx(target[name]["slope"], abs=0.0002)
                if t == 16 or tag == 4:
                    assert (-slope / 30 > 0) == (name == "full")
