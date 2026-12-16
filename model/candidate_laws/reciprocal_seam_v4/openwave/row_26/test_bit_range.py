"""Recheck the exact bound and compare with the actual local readouts."""

import json
from math import log

from flint import fmpq
import numpy as np
import pytest

from . import bit_range as br, shared_source as src


def test_certificate_and_missing_constraints():
    saved = json.loads(br.OUT.read_text())
    assert saved["manifest"] == json.loads(br.INPUTS.read_text())["manifest"]
    assert saved["summary"] == br.check(saved["rays"])
    info = saved["summary"]
    assert (info["vertices"], info["saturating"]) == (46, 2)
    assert fmpq(info["min_positive"]) > fmpq(7, 100)
    with pytest.raises(AssertionError):
        br.check([saved["rays"][0]] * 20)


def test_polynomial_including_unphysical_vertices():
    matrices = br.basis()
    arrays = [np.array(mat.tolist(), dtype=float) for mat in matrices]
    outside = False
    for z in br.vertices(json.loads(br.OUT.read_text())["rays"], matrices):
        rho = (
            np.eye(40)
            + sum(float(x) * m for x, m in zip(z.entries(), arrays, strict=True))
        ) / 20
        p = np.linalg.eigvalsh(rho)
        outside |= p.min() < -1e-8
        r = 1 - 10 * p
        g = p * (r + r**2 / 2 + r**3 / 3)
        assert abs(g.sum() / 2 - float(br.bound(z, matrices))) < 1e-10
    assert outside


def test_attainment_from_local_comparisons():
    for t in (-1, -0.5, 0, 0.5, 1):
        rho = (src.ID + t * src.R) / 20
        assert abs(np.vdot(src.Q, rho) - 4.8) < 1e-12
        readings = np.einsum("aij,ji->a", src.panel(2), rho).real
        assert abs(readings[-1] - (0.5 + t / 5)) < 1e-12
        s = src.entropy(src.recover(2, readings))
        if abs(t) == 1:
            assert abs(s - log(10)) < 1e-11
        elif t:
            assert log(10) < s < log(20)
        else:
            assert abs(s - log(20)) < 1e-11
