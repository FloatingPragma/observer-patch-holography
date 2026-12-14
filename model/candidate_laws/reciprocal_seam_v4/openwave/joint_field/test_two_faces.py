"""Cross-check the chart and the two local readers on disjoint sets of observables."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import sphere_field as sf
from . import two_faces as local

HERE = Path(__file__).parent


@pytest.fixture(scope="module")
def run():
    return sf.export()


def test_all_stops(run):
    coarse = sf.export(cap=10)
    for key in ("mean", "cov_change", "exchange"):
        np.testing.assert_allclose(run[key], coarse[key], atol=2e-12, rtol=0)
    expected = json.loads((HERE / "sphere_field.json").read_bytes())
    assert sf.sphere_input.read() == expected["source"]
    assert expected["cutoff"] == sf.CAP
    for arm, row in zip(sf.receipt(run), expected["arms"], strict=True):
        assert arm["arm"] == row["arm"]
        for a, b in zip(arm["readings"], row["readings"], strict=True):
            assert set(a) == set(b) and max(abs(a[k] - b[k]) for k in b) < 1e-12


def test_held_field_rotates_freely(run):
    # The second sharp word of the parked mixture carries a real initial displacement.
    k = run["eigenvalues"]
    nu = run["omega"]
    d = run["active_sample"]
    x = sf.J / np.sqrt(sf.KAPPA) * d / k
    p = -sf.H * k * x / 2
    for t, mat in enumerate(run["transform"]):
        v = np.r_[x, p]
        np.testing.assert_allclose(mat @ run["mean"][t, 5], v / 2, atol=2e-12, rtol=0)
        np.testing.assert_allclose(
            mat @ run["cov_change"][t, 5] @ mat.T,
            np.outer(v, v) / 4,
            atol=2e-12,
            rtol=0,
        )
        co = 1 - sf.H**2 * k / 2
        x, p = co * x + sf.H * p, co * p - sf.H * nu**2 * x
    assert abs(sf.field_energy(run).sum(axis=2)[4, 5] - 0.04021094789053) < 2e-12


def test_local_against_full(run):
    values = local.compare(run)
    assert values["local"].shape == (4, 6)
    np.testing.assert_allclose(values["local"], values["full"], rtol=0, atol=2e-12)
    np.testing.assert_allclose(values["faces"], values["remainder"], rtol=0, atol=2e-12)
    np.testing.assert_allclose(values["full"][:, 5], 0, rtol=0, atol=2e-12)
    assert min(values["faces"][0, 4], -values["faces"][1, 4]) > 0.0008
    # Ignoring the static projection or measuring only the displacement misses the reading.
    assert abs(values["static_per_tip"] * np.diff(values["tip"][:, 0])[0]) > 0.034
    assert values["full"][0, 4] > 0.0024
    assert abs(values["before"][0, 4, 0] - values["after"][0, 4, 0]) < 1e-12


def test_rounded_receipt(run):
    doc = json.loads((HERE / "two_faces.json").read_bytes())
    assert doc["arms"] == list(sf.ARMS)
    assert doc["neighbours"] == [7, 37, 40, 41, 47, 127, 128]
    rebuilt = local.read(run)
    for field in ("source", "cutoff", "arms", "neighbours", "unit"):
        assert rebuilt[field] == doc[field]
    for key, x in rebuilt["values"].items():
        assert np.max(abs(np.array(x) - doc["values"][key])) <= 1
    vals = {key: np.array(x) * float(doc["unit"]) for key, x in doc["values"].items()}
    delta = vals["after"] - vals["before"]
    inferred = delta @ np.array([0.5, 0.5, -0.5]) - vals["static_per_tip"] * np.diff(
        vals["tip"], axis=0
    )
    np.testing.assert_allclose(inferred, vals["full"], atol=4e-10, rtol=0)
    signs = np.diff(vals["odd"], axis=0) * np.pi / 2
    np.testing.assert_allclose(delta[:, :, 0] / 6 + signs, 0, atol=2e-10, rtol=0)
    np.testing.assert_allclose(
        (delta[:, :, 1] - delta[:, :, 2]) / 6, vals["remainder"], rtol=0, atol=2e-10
    )
