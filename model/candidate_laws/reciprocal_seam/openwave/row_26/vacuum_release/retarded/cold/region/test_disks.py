"""Independent checks of angular whitening, propagation and the finite bound."""

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    disks as d,
    ceiling as c,
)


def test_direct():
    side, T, radius = 64, 14, 3
    count, got = d.read(side, radius, (T,), 1)
    theta, _ = c.spectrum(side)
    f = np.exp(-2j * np.pi * np.arange(side) / side)
    lam = (1 - np.cos(theta)) * 18
    g = (1 - f[:, None]) / (36 * np.sqrt(lam * (1 - lam / 36)))
    power = lam / (36 * np.sqrt(lam * (1 - lam / 36)))
    power[0, 0] = 0
    v = np.fft.ifft2(power).real
    w = d.window((T - np.arange(T + 1)) * d.C / 2)
    z = np.stack([np.fft.ifft2(g * np.exp(1j * n * theta)) for n in range(T + 1)])
    for r in range(radius + 1):
        xy = np.array(
            [
                (x, y)
                for x in range(-r, r + 1)
                for y in range(-r, r + 1)
                if x * x + x * y + y * y <= r * r
            ]
        )
        assert len(xy) == count[r]
        V = v[tuple((xy[:, None] - xy).T)]
        for j, offset in enumerate(d.OFFSETS):
            p, q = (xy - offset).T
            a = z[:, p, q]
            dv = 2 * d.Q**2 * ((a.T * w) @ a).imag
            h = 0.0001
            direct = (
                np.linalg.slogdet(V + h * dv)[1] - np.linalg.slogdet(V - h * dv)[1]
            ) / (4 * h)
            np.testing.assert_allclose(got[0, j, r], direct, atol=2e-9)


def test_bound():
    theta, m = c.spectrum(10)
    for T in (1, 5, 9, 19, 40):
        w = d.window((T - np.arange(T + 1)) * d.C / 2)
        z = np.sqrt(m.ravel()) * np.exp(1j * np.outer(np.arange(T + 1), theta))
        A = d.Q**2 * ((z.T * w) @ z)
        np.testing.assert_allclose(
            np.trace(A).imag, c.complete(theta, m, T, 1), atol=1e-14
        )
        assert np.linalg.norm(A, ord="nuc") <= c.split(theta, m, T + 1)["ceiling"]


def test_intercept():
    r = np.arange(1, 57)
    slopes = np.r_[0, 1.23 * r - 7.34 / r]
    for a, b in ((42, 48), (48, 55)):
        np.testing.assert_allclose(d.projection(a, b, slopes), 1.23)


def test_paired():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
        pair,
        cadence,
    )

    obj = pair.join()
    x, y = obj["slopes"].values()
    np.testing.assert_allclose(x["history"], y["history"], rtol=1e-13)
    for f in ("1024", "2048"):
        assert min(x["per_rate_flux"][f]) > 1.1 * max(y["per_rate_flux"][f])
    p = obj["cone"]
    assert p["required_index_difference"] < 0 < p["measured_per_renewal"]
    assert p["pairs"] == 30
    data = cadence.bounds()
    low, high = data["period_in_comparisons"]
    assert 2 < low < high < 3
    assert (
        data["gains"]["334"]
        < data["ball_target"]
        < data["gains"]["392"]
        < data["gain_lower"]
    )
