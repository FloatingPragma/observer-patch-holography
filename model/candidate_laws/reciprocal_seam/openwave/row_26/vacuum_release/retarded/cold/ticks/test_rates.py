import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.ticks import (
    compare as c,
    flash,
)


def test_rates():
    data = json.loads((c.HERE / "readings.json").read_text())
    shell = json.loads((c.HERE.parent / "dual" / "survey.json").read_text())
    for name in ("fine", "coarse"):
        for i, row in enumerate(data[name]):
            single = np.array(shell[name][i]["one"])
            angles = (
                single[:, [0, 3]].mean(axis=1),
                single[:, [1, 2, 4, 5]].mean(axis=1),
                single.mean(axis=1),
            )
            np.testing.assert_allclose(row["change"][0], np.array(angles).T, rtol=1e-11)
            a, b = map(np.array, (row["mass_ratio"], row["second_ratio"]))
            assert np.max(abs(a / row["prediction"] - 1)) < 0.0013
            assert abs(a[0] / shell[name][i]["length"] - 1) < 0.0012
            assert a[1] > 2.34 * a[0] > 0 and max(abs(b)) < 0.000003
            assert np.all(b < 0)


def test_blank_spectral_weights():
    g = np.arange(1024) * np.pi / 1024
    k = g[None, :]
    h = g[:, None]
    lam = 4 * (np.sin(k) ** 2 + np.sin(h) ** 2 + np.sin(k - h) ** 2)
    lam[0, 0] = 1
    amp = 4 * np.sin(h) ** 2 / (36 * lam * np.sqrt(lam * (1 - lam / 36)))
    wanted = [np.mean(amp * (lam / 9) ** i) for i in range(3)]
    seen = json.loads((c.HERE / "readings.json").read_text())["fine"][0]["variance"]
    np.testing.assert_allclose(wanted[1:], seen[1:], rtol=1e-8)
    np.testing.assert_allclose(wanted[0], seen[0], rtol=0.002)


def test_flash():
    result = flash.data()
    assert result == json.loads((c.HERE / "flash.json").read_text())
    for key, r in result.items():
        a = np.array(r["trace"])
        assert not np.any(a[:, :12])
        if key == "turned":
            assert r["bearing_contrast"] > 0.025
        else:
            np.testing.assert_allclose(a[1], a[2], atol=1e-16)
    radial = result["radial"]
    assert radial == result["bypass"]
    assert radial["peak"][0] == 37 and result["extra_pitch"]["peak"][0] == 39
    np.testing.assert_allclose(radial["trace"][0][13], 1 / (3 * 9**12), rtol=2e-15)
    assert not result["extra_pitch"]["trace"][0][13]


def test_variance_coefficients():
    data = json.loads((c.HERE / "readings.json").read_text())
    for case in data["fine"]:
        v = case["variance"]
        H = c.CHARGE**2 * np.pi * c.mesh.K**2 / (2 * c.mesh.C * v[0])
        for j, (a, b, bound) in enumerate(
            [(-1 / 8, 1 - 4 / np.pi, 0.00163), (123 / 128, 3 / 8, 0.00384)], start=1
        ):
            expected = (
                H
                * v[0]
                / v[j]
                * c.mesh.C ** (2 * j)
                / c.RADII[:, None].astype(float) ** (2 * j + 1)
                * np.array([a, (a + 3 * b) / 4, (a + b) / 2])
            )
            assert np.max(abs(np.array(case["change"][j]) / expected - 1)) < bound
