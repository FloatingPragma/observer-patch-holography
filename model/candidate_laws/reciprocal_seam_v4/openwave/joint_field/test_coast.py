"""Verify the held-source interval with raw face updates, independently of rotation."""

import json
from pathlib import Path
import numpy as np
import pytest
from scipy.sparse import csr_matrix
from . import coast


@pytest.fixture(scope="module")
def example():
    run = coast.sf.export()
    z = coast.export(run)
    record = coast.receipt(run, z)
    old = json.loads(Path(coast.__file__).with_suffix(".json").read_text())
    assert record.keys() == old.keys()
    for key, x in record.items():
        if key in ("mean", "second_excess"):
            assert np.max(abs(np.array(x) - old[key])) <= 1
        elif key in (
            "field_price_at_hold",
            "phase_average",
            "vacuum_variance",
            "minimum_angle_gap",
        ):
            np.testing.assert_allclose(x, old[key], atol=1e-11, rtol=0)
        else:
            assert x == old[key]
    return run, z


def test_direct_face_update(example):
    run, z = example
    c = csr_matrix(z["C"])
    a = z["area"][:, None]
    q, r = np.split(z["F"][4], 2)
    p = r + (c.T @ (c @ q)) / 6
    for t in range(5, 51):
        p = p - (c.T @ (c @ q)) / 3
        q = q + p / a / 3
        f = np.vstack([q, p - (c.T @ (c @ q)) / 6])
        np.testing.assert_allclose(f, z["F"][t], atol=3e-12, rtol=0)
        np.testing.assert_allclose(
            run["mean"][4] @ f.T, z["mu"][t, :6], atol=3e-12, rtol=0
        )
        np.testing.assert_array_equal(z["delta"][t], z["delta"][4])
    assert not np.any(z["delta"][:, 6]) and not np.any(z["mu"][:, 6])
    np.testing.assert_allclose(
        z["H_eff"][:5, :6], coast.sf.field_energy(run).sum(2), atol=2e-12, rtol=0
    )


def test_local_return_and_random_phases(example):
    run, z = example
    result = coast.receipt(run, z)
    a = np.array(result["second_excess"]) * result["unit"]
    assert a[50, 0] > 2 * a[30, 0] and a[50, 0] > 6 * result["phase_average"][0]
    assert np.all(a[:, 6] == 0)
    # For each real oscillator, two orthogonal phase settings suffice to
    # average one quadratic. Remove cross-mode terms by averaging independently.
    x, p = np.split(run["transform"][4], 2)
    r = run["active_sample"]
    v = run["omega"]
    coeffs = np.vstack((r[:, None] * x, (r / v)[:, None] * p))
    avg = coeffs.T @ coeffs / 2
    m = run["mean"][4]
    expected = np.einsum(
        "ijk,jk->i", run["cov_change"][4] + m[:, :, None] * m[:, None, :], avg
    )
    np.testing.assert_allclose(
        result["phase_average"][:6], expected, atol=1e-12, rtol=0
    )
