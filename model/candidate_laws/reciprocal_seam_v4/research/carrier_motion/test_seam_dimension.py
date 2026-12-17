"""Independent torus calculation and spectral controls."""

import numpy as np
from scipy.integrate import quad
from scipy.special import j1

from . import seam_dimension as reader
from . import seam_dimension_signs as source
from .test_motion import same, saved


def test_replay():
    raw, old = source.make(), saved("seam_dimension_signs")
    for name, panel in raw["panels"].items():
        for key in ("same_and_remote", "opposite_polarity"):
            # One unit in the final decimal digit is 1e-10 in a sign mean.
            assert (
                np.max(abs(np.array(panel.pop(key)) - old["panels"][name].pop(key)))
                <= 2
            )
    assert raw == old
    same(reader.make(), saved("seam_dimension"))


def test_torus_without_pulse_inversion():
    for name, (p, q, _, r, b, _) in source.PAIRS.items():
        i, j = np.indices((source.SIDE,) * 2) * 2 * np.pi / source.SIDE
        m = 6 - 2 * (np.cos(i) + np.cos(j) + np.cos(i - j))
        m[0, 0] = 1
        theta = np.arccos(1 - m / 18)
        w = (
            1 - (np.sinc(theta * r / (2 * np.pi)) / np.sinc(theta / (2 * np.pi))) ** 2
        ) ** 2 / np.sin(theta)
        w[0, 0] = 0
        off = np.exp(1j * ((p[0] - q[0]) * i + (p[1] - q[1]) * j))
        cs = []
        for t in range(3 * b - 2):
            k = w * np.exp(-1j * theta * t)
            cs.append([k.sum() / w.sum(), (k * off).sum() / w.sum()])
        u = np.arange(b)[:, None] + np.arange(b)
        u = np.bincount((u[:, :, None] + np.arange(b)).ravel()) / b**3
        z = np.arange(len(u))
        f = np.exp(1j * 18 * z / b) * u
        lag = np.abs(z[:, None] - z)
        c = np.array(cs)[lag] ** 2
        a = np.einsum(
            "j,jlk,l->k",
            f,
            np.where((z[:, None] >= z)[..., None], c, c.conj()),
            f.conj(),
        ).real
        s = saved("seam_dimension")["panels"][name]
        assert (
            s["selected"]["bounds"][0]
            <= a[1] / a[0]
            <= s["selected"]["bounds"][1]
            < -0.19
        )
        assert s["lower_frequency"]["bounds"][0] > 0.62
        assert s["no_temporal_phase"]["bounds"][0] > -0.02


def test_continuum_spectral_average():
    for freq, tag in [(4.5, "upper_test_frequency"), (1.5, "control_frequency")]:

        def w(x, freq=freq):
            return np.sinc(2 * (x - freq) / np.pi) ** 6

        # Angular average of two independent planar legs at fixed total E.
        from scipy.special import j0

        for e in [0.5, 1.5, 4.5, 7.5]:
            assert (
                abs(quad(lambda x, e=e: j0(x) * j0(e - x), 0, e)[0] - np.sin(e)) < 1e-11
            )
        x = quad(lambda x: w(x) * np.sin(x), 0, 200, limit=300, epsabs=1.0e-12)[0]
        y = quad(lambda x: w(x) * x, 0, 200, limit=300, epsabs=1.0e-12)[0]
        a, b = reader.make()[tag]["full"]
        assert a <= x / y <= b
    r = np.linspace(0.0001, 200, 10001)
    assert np.min(2 * j1(r) / r) > -2 / 15
    assert min(np.sinc(r / np.pi)) > -0.22
    assert reader.make()["panels"]["R"]["unsquared"]["bounds"][1] < -0.247
