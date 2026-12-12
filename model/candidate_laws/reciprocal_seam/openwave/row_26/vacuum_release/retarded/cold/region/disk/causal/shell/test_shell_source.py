"""Independent raw face dynamics, modal work and comparison to one tour."""

import json
from pathlib import Path
import numpy as np
import pytest

HERE = Path(__file__).parent


def module():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell import (
        read,
    )

    return read


def test_intervals():
    for table in json.loads((HERE / "bounds.json").read_text()).values():
        assert set(table) == {"0,1", "0,-1", "1,1", "2,1", "3,1", "3,-1"}
        for rows in table.values():
            assert len(rows) == 3
            for t, row in enumerate(rows):
                for name, (lo, hi) in row.items():
                    if name == "change_per_phase":
                        assert 0 < t <= 2 and -0.002483 <= lo < hi <= 0.002382
                    elif name == "phase":
                        assert 0.965755 <= lo < hi <= 1.010885
                    else:
                        assert name == "local" and 1.015785 <= lo < hi <= 1.204854


def test_raw_modes_and_cost_on_each_sector():
    m = module()
    s = m.s
    n = 48
    x, y = np.mgrid[:n, :n] * np.pi / n
    lam = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)
    aa = 1 - lam / 36
    th = 2 * np.arcsin(np.sqrt(lam) / 6)
    gain = np.divide(th, np.sin(th), out=np.ones_like(th), where=th != 0)

    def raw(vectors):
        a = np.zeros((len(vectors), n, n))
        for i, v in enumerate(vectors):
            for point, value in v.items():
                a[(i, *point)] = value
        return a

    def lift(a):
        return np.array([[float(t) for t in row] for row in a.tolist()])

    def fourier(z):
        return np.fft.fft2(z, norm="ortho")

    def lap(z):
        return np.fft.ifft2(lam * fourier(z), norm="ortho").real

    with m.ctx.workdps(65):
        ker = s.d.kernels(n, 8, price=True)
        count = 0
        for sector in s.SPLIT:
            small = raw(s.basis(4, *sector))
            large = raw(s.basis(7, *sector))
            count += len(small)
            z0 = np.zeros_like(small)
            q = np.concatenate([small, z0])
            p = np.concatenate([z0, lap(small)])
            w = lift(m.work(sector, ker[2]))
            norm = np.sum(large**2, axis=(1, 2))
            for Q, P in m.launches(sector):
                np.testing.assert_allclose(
                    lift(Q).T @ large.reshape(len(norm), -1),
                    q.reshape(len(q), -1),
                    atol=1e-12,
                )
                np.testing.assert_allclose(
                    (lift(P).T / norm) @ large.reshape(len(norm), -1),
                    p.reshape(len(p), -1),
                    atol=1e-12,
                )

                def form(z, f):
                    a = fourier(z).reshape(len(z), -1)
                    return ((a * (f * gain).ravel()) @ a.conj().T).real / 6

                np.testing.assert_allclose(form(q, lam) + form(p, aa), w, atol=5e-11)
                z = q + p / 6
                p = p - lap(z) / 3
                q = z + p / 6
        assert count == 61


def test_actual_tour():
    m = module()
    s = m.s
    with m.ctx.workdps(165):
        case = json.loads((HERE.parent / "readings.json").read_text())["charts"][1]
        assert case["period"] == 384
        a, b = case["radii"]
        sector = (0, 1)
        X, Y = m.pair(sector, s.d.kernels(384, 16))
        for k, (q, p) in enumerate(m.launches(sector)):
            rec = case["records"][k]
            assert rec["age"] == k and rec["profile"] == "one"
            direct = (
                (b * rec["outer"] - a * rec["inner"])
                / (b * b - a * a)
                / np.pi
                / np.sqrt(6)
            )
            estimated = (
                float((q.transpose() * X * q + p.transpose() * Y * p)[0, 0]) / 18
            )
            np.testing.assert_allclose(estimated, direct, rtol=2e-12)
