"""Independent position-space checks and withheld observer comparisons."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold import (
    measure as m,
    ruler,
)


def test_unrestricted_landings():
    grid, sizes, w1, w2 = m.prepare()
    assert list(sizes) == [6, 36, 204]
    labels = 3 * grid[:, None, :] + m.V
    vertices, lut = np.unique(labels.reshape(-1, 2), axis=0, return_inverse=True)
    lut = lut.reshape(labels.shape[:2])
    coords = vertices @ m.B / 3
    r2 = (coords**2).sum(axis=1)
    psi = np.maximum(1 - r2 / m.WIDTHS[:, None] ** 2, 0) ** 3
    psi /= np.linalg.norm(psi, axis=1)[:, None]
    near = np.isclose(((coords[:, None] - coords) ** 2).sum(axis=-1), 1 / 3)
    np.testing.assert_equal(near[psi[-1] > 0].sum(axis=1), 3)
    # Arbitrary link phases test both orientation and double-path products.
    rng = np.random.default_rng(6168)
    h = rng.standard_normal(near.shape)
    h = h - h.T
    generator = np.eye(len(vertices)) * 1.5 - 0.5 * near * np.exp(1j * h)
    out = psi @ generator.T
    twice = out @ generator.T
    work = (psi * out.real).sum(axis=1)
    motion = 2 * (abs(out) ** 2 - psi * twice.real) @ coords
    steps = h[np.roll(lut, 1, axis=1), lut]
    np.testing.assert_allclose(work, 1.5 - (w1 * np.cos(steps)).sum((1, 2)), atol=2e-15)
    pair = steps + np.roll(steps, -1, axis=1)
    np.testing.assert_allclose(
        motion, (w2 * np.cos(pair)).sum(axis=1) @ m.CORNER / 2, atol=3e-15
    )


def test_translated_moments():
    grid, _, w1, w2 = m.prepare()
    _, L = m.moments(grid, w1, w2)
    for angle in (0.0, 0.183, 1.54):
        n = np.array([np.cos(angle), np.sin(angle)])
        t = np.array([-n[1], n[0]])
        directions = m.U @ m.B
        x = directions @ n
        y = directions @ t
        total = np.zeros((len(w1), 2))
        for j, v in enumerate(m.CORNER):
            for a in [j, (j + 1) % 6]:
                mid = grid @ m.B + directions[a] / 2
                for b in [j, (j + 1) % 6]:
                    factor = x[b] * (x[a] * (mid @ n) / 2 - y[a] * (mid @ t))
                    total += (w2[:, :, j] @ factor)[:, None] * v
        np.testing.assert_allclose(total, -L[:, None] * n / 32, atol=4e-15)


def test_work_and_acceleration():
    data = json.loads((m.HERE / "readings.json").read_text())
    coarse, fine = ({}, {})
    for r in data["rows"]:
        key = (r["charge"], r["R"], r["width"], r["T"])
        table = (coarse, fine)[r["mesh"]]
        assert key not in table
        table[key] = r
        assert r["inward"] > 0 and r["outward_from_prices"] > 0
        scans = np.asarray(r["bins"])
        np.testing.assert_allclose(scans[:, 1] - scans[:, 2], 0, atol=6e-15)
        assert np.linalg.eigvalsh(r["mobility"])[0] > 0
    assert len(coarse) == len(fine) == 24
    for k, r in fine.items():
        for q in ("price_ratio", "motion_ratio"):
            assert abs(r[q] - 1) < 0.0024
            assert abs(coarse[k][q] / r[q] - 1) < 0.00106


def test_withheld_charge_and_projection():
    data = json.loads((m.HERE / "ruler.json").read_text())
    radii = ruler.RADII[:, None]
    for name, rows in data.items():
        for row in rows:
            assert row["err_two"] < 0.000261
            assert row["err_raw"] < 0.00166
            if name == "fine":
                assert row["err_projector"] < 0.0002361
            assert abs(row["inserted"] - 0.001) < 1e-14
        for train, test in zip(rows[::2], rows[1::2], strict=True):
            assert (
                train["charge"] == -3
                and test["charge"] == 1
                and train["wait"] == test["wait"]
            )
            fitted = np.array(train["metric"])
            for label, steps, bound in [
                ("one", m.D1, 0.000116),
                ("two", m.D2, 0.000425),
            ]:
                seen = np.array(test[label])
                expected = fitted @ ruler.fit(steps).T
                delta = expected - (seen + np.roll(seen, 3, axis=1)) / 2
                assert np.max(abs(delta * radii / train["H"])) < bound
    r = np.array([1.0, 1.25, 2.0, 6.25, 23.5])
    np.testing.assert_allclose(
        ruler.flux(r, [0.016, 0.0, 0.5] / r[:, None]), 0.008, atol=1e-15
    )
