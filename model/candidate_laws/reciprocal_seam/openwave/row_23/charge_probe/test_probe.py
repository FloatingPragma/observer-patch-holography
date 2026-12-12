"""Independent Fock, stationary-price and detector checks."""

from itertools import product
import json
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_23.charge_probe import study as p

DATA = json.loads(p.FILE.read_bytes())


def test_replay():
    assert DATA == p.run()


def displacement(x):
    lower = np.diag(np.sqrt(np.arange(1, 12)), 1)
    return expm(x * lower.T - x.conjugate() * lower)


def test_modes():
    # Solve the seam-side operator and explicitly exponentiate the two
    # displacements on both sides of every freely rotating oscillator.
    t, c, area, D, _, _ = p.acquire.chart(1)
    C = c.toarray()
    k, U = np.linalg.eigh((C / area) @ C.T)
    U = U[:, -26:]
    k = k[-26:]
    nu = np.sqrt(k * (1 - k / 36))
    R = 1 - k / 18 - 1j * nu / 3
    q0 = np.eye(80)
    for row in DATA["contacts"]:
        i, j = row["owners"]
        for key, guards in [("stationary", [12, 19, 45]), ("relocated", [12, 19, 0])]:

            def least(h):
                q = q0[guards].sum(axis=0) - 3 * q0[h]
                flow = np.linalg.lstsq(D.toarray(), q, rcond=None)[0]
                return flow @ flow / 18

            assert abs((least(j) - least(i)) / 6 - row[key] / p.UNIT) < 3e-14
        gap = row["stationary"] / p.UNIT
        profile = 3 * U[t.seams.index((i, j))]
        a = profile * (nu - 1j * k / 6) / np.sqrt(36 * k * nu)
        for n in [1, 13]:
            # Local matrix entries for <0| and <1|. No overlap formula.
            blocks = np.stack(
                [
                    np.diag(r.conjugate() ** (n * np.arange(12)))
                    @ displacement(-x)
                    @ np.diag(r ** (n * np.arange(12)))
                    @ displacement(x)
                    for r, x in zip(R, a)
                ]
            )
            v = blocks[:, 0, 0]
            F = np.outer(blocks[:, 1, 0] / v, blocks[:, 0, 1] / v)
            np.fill_diagonal(F, blocks[:, 1, 1] / v)
            z = np.prod(v) * np.exp(-1j * gap * n)
            rec = row["ordinary"]
            if n == 1:
                assert abs(z - p.read(rec["vacuum"])) < 2e-13
                np.testing.assert_allclose(
                    z * F.diagonal(),
                    list(map(p.read, rec["lines"])),
                    atol=2e-13,
                    rtol=0,
                )
            else:
                bright = a / np.linalg.norm(a)
                prior = json.loads(
                    (p.HERE.parent / "free_response/result.json").read_bytes()
                )
                angle = next(
                    x["angles"] for x in prior["readings"] if x["owners"] == [i, j]
                )
                dark = bright * np.exp(
                    1j * np.repeat(angle, [3, 6, 17]) / prior["unit"]
                )
                test = z * np.array(
                    [
                        1,
                        np.vdot(bright, F @ bright),
                        np.vdot(dark, F @ dark),
                        np.trace(F) / 26,
                    ]
                )
                np.testing.assert_allclose(
                    test, list(map(p.read, rec["held"])), atol=5e-13, rtol=0
                )


def test_relative_rotation():
    rng = np.random.default_rng(64)

    def draw():
        return np.linalg.qr(rng.normal(size=(26, 26)) + 1j * rng.normal(size=(26, 26)))[
            0
        ]

    for n in (1, 13):
        x, y = (np.linalg.matrix_power(draw(), n) for _ in range(2))
        a = rng.normal(size=26) * 0.031
        f = p.record(a, x, y, 0.1, 1)
        d = (y - p.EYE) @ a
        gap = x - y
        exact = (np.linalg.norm(gap) ** 2 - np.linalg.norm(d.conj() @ gap) ** 2) / 2
        assert abs(p.deficit(*f) - exact) < 2e-12
        # A common arbitrary rotation cannot be distinguished.
        assert abs(p.deficit(*p.record(a, x, x, 0.1, 1))) < 2e-12


def test_controller_and_limits():
    for r in DATA["contacts"]:
        assert r["immediate"]["fixed"]["deficit_pp12"] > 1e11
        assert r["immediate"]["ordinary"]["deficit_pp12"] == 0
        checks = r["checks"]
        for j, n in enumerate(DATA["waits"]):
            native = checks["ordinary"][j]["raw"]
            rotation = checks["rotation"][j]["raw"]
            wrapped = checks["wrapped"][j]["raw"]
            assert abs(p.read(native[0]) - p.read(rotation[0])) < 4e-14
            assert p.deficit(*rotation) > 0.15
            assert (p.deficit(*wrapped) > 0.1) == (n == 1)
            for changes in product((-1e8, 1e8), repeat=4):
                shifted = np.array(native) + np.reshape(changes, (2, 2))
                assert abs(p.deficit(*shifted)) < 0.000161
        assert r["stationary"] * r["relocated"] < 0
        for key, lo, hi in [
            ("ordinary", 0.999998, 1.000002),
            ("inserted", 1.1169, 1.4831),
        ]:
            q = r[key]
            a, b = np.array(q["gain_pp8"]) / 1e8
            assert lo < a <= b < hi
            for x, y in zip(q["held"], q["prediction"], strict=True):
                assert abs(p.read(x) - p.read(y)) < 1e-11


def test_all_balances():
    from itertools import combinations
    from fractions import Fraction

    _, _, _, D, _, _ = p.acquire.chart(1)
    X = np.linalg.pinv(D.toarray())
    for row, z in zip(DATA["contacts"], DATA["survey"], strict=True):
        i, j = row["owners"]
        guards = np.array(list(combinations(sorted(set(range(80)) - {i, j}), 3)))
        delta = 3 * (X[:, i] - X[:, j])
        q = delta @ X
        beat = (2 * q[guards].sum(axis=1) - 6 * q[i] + delta @ delta) / 108
        assert z["placements"] == len(beat) == 76076
        assert int((beat > 0).sum()) == z["positive"]
        assert abs(abs(beat).min() - float(Fraction(z["min_abs"]))) < 1e-13
        assert abs(abs(beat).max() - float(Fraction(z["max_abs"]))) < 1e-13
        assert (
            abs(abs(beat[(guards == z["closest"]).all(axis=1)][0]) - abs(beat).min())
            < 1e-13
        )
