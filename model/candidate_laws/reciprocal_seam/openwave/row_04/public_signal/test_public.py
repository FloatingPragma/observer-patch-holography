"""Independently accumulate the echo phase and the receiver readings after a strict write."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.public_signal import (
    measure as m,
)


def data():
    return json.loads((m.HERE / "result.json").read_bytes())


def test_read_again():
    r = data()
    assert r == m.run()
    for row in r["rows"]:
        assert row["margins"][-1] > 1.20e-7
        assert row["separated_min"] > 0.00706
        assert row["fraction_upper"] < 0.000187
        assert min(row["late"], row["silent"]) > 0.01
        assert (row["stopped"] == 0) == (row["age"] == 0)
        assert (
            abs(row["score"]) + row["weight"] * r["long_product_error"] / 4
            < r["occupation_upper"]
        )
        # Check unsquared inequality strictly fails beyond the claimed ceiling.
        v = row["contrast"]
        p = row["fraction_upper"]
        D = r["occupation_upper"]
        assert p * v > r["visibility_error"] + D + 2 * np.sqrt(
            D * (1 - v**2 + p / r["power"])
        )


def test_seams():
    # Stationary blank and moving history computed without powers of the free rotation.
    r = data()
    t, c, area, D, _, _ = m.src.chart(1)
    c = c.toarray()
    x, j = map(t.seams.index, [(32, 70), (52, 56)])
    q = np.zeros(D.shape[0])
    q[[33, 35, 14, 15, 29, 31]] = 1
    q[[32, 17]] = -3
    E0 = np.linalg.lstsq(D.toarray(), q, rcond=None)[0]
    J = np.zeros(len(t.seams))
    J[x] = 3
    field = m.base.local.Field(c, area, t.seams, 1)
    records = {row["age"]: row for row in r["rows"]}
    E = np.zeros_like(J)
    phase = 0.0
    phi = np.zeros(len(area))
    rec = []
    for n in range(max(records) + r["width"]):
        rec.append(E[j])
        if n in records:
            a = field.u.T @ E / field.k
            b = field.v.T @ (phi / np.sqrt(area))
            s = np.sum(
                ((field.nu * a) ** 2 + (b - field.k * a / 6) ** 2) / (36 * field.nu)
            )
            echo = np.exp(-s / 2 + 1j * phase)
            blank = records[n]["blank"]
            assert abs(echo - (2 * blank[0] - 1 + 1j * (2 * blank[1] - 1))) < 2e-8
        phase -= (3 + 2 * E0[x] + E[x]) / 36
        phi -= c.T @ (E + J) / 3
        E += c @ (phi / area) / 3
    assert max(abs(np.array(rec[:4]))) < 1e-13 and abs(rec[4]) > 1e-6
    for n, row in records.items():
        h = np.array(rec[n : n + r["width"]])
        products = np.array(row["products"])
        blank = np.array(records[0]["products"])
        a = np.array(rec[: r["width"]])
        np.testing.assert_allclose(
            products - blank,
            ((np.outer(h, h) - np.outer(a, a)) / 2)[np.triu_indices(len(h))],
            atol=5e-10,
            rtol=0,
        )


def test_alternative_completions():
    r = data()
    k = r["width"]
    t = np.arange(k)
    H = np.zeros((k, k))
    lags = t[None, :] - t[:, None]
    for row in r["rows"]:
        H[np.triu_indices(k)] = row["products"]
        H[np.tril_indices(k, -1)] = H.T[np.tril_indices(k, -1)]
        measured = H - 9j * np.sign(lags) * np.array(r["pilot"])[abs(lags)]
        assert np.linalg.eigvalsh(measured)[0] > -2e-11
        # A charge copy zeros the echo. Ignoring the phase-response
        # calibration leaves a positive classical matrix on this sample.
        for other, vis in [(measured, 0), (H, row["contrast"])]:
            assert m.bank(other, r["delta"], vis) < 0
        assert m.bank(measured, 0, row["contrast"]) < 0
        delta = r["delta"] - r["jump_error"]
        v = row["contrast"] - r["visibility_error"]
        root = np.linalg.eigvalsh(measured - (delta * v / 2) ** 2)[0]
        assert root < -r["ordered_error"]
