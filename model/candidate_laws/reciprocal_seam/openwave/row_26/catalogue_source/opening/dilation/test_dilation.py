"""Compare two continuations and one deliberately broken contact boundary."""

from fractions import Fraction as Q
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening.dilation import (
    read as r,
)


def test_rational():
    assert r.m.matches(r.HERE / "readings.json", r.run())


def test_spectral():
    _, patches, _ = r.m.source_data()
    for row in r.run()["cases"]:
        patch = next(u for u in patches if u["ids"][:2] == row["faces"])
        e = next(
            i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == row["partners"]
        )
        left, right = map(np.array, (patch["left"], patch["right"]))
        area = np.array(patch["corners"]) / 6
        seq = np.array([float(Q(x)) for x in row["phase_minus_linear"]])
        vals = []
        for mode in ("keep", "attach", "break"):
            C = (
                np.eye(len(area))[left]
                - (right[:, None] >= 0) * np.eye(len(area))[right]
            )
            a = area
            if mode == "break":
                C[right < 0] = 0
            if mode == "attach":
                C = np.column_stack((C, -np.eye(len(left))[:, right < 0]))
                a = np.r_[area, np.full(sum(right < 0), 3)]
            lam, U = np.linalg.eigh((C / a) @ C.T)
            assert max(lam) < 9 + 1e-10
            positive = lam > 1e-9
            theta = np.arccos(1 - lam[positive] / 18)
            weights = U[e, positive] ** 2
            n = np.arange(1, len(seq) + 2)
            observed = (
                n * sum(weights)
                - np.sin(np.outer(n, theta)) @ (weights / np.sin(theta))
            ) / 12
            if mode == "break":
                assert abs(observed[-2] - seq[-1]) > 1e-12
                continue
            np.testing.assert_allclose(observed[:-1], seq, rtol=0, atol=2e-14)
            vals.append(observed[-1])

            def price(scale):
                ang = 2 * np.arcsin(np.sqrt(lam[positive] / (36 * scale)))
                return weights @ (ang / np.sin(ang) - 1) / 8

            h = 1e-3
            slope = (
                price(1 + 2 * h)
                - 8 * price(1 + h)
                + 8 * price(1 - h)
                - price(1 - 2 * h)
            ) / (12 * h)
            for label, actual in [
                ("clock_minus_quadratic", price(1)),
                ("minus_area_derivative", slope),
            ]:
                lo, hi = [float(Q(t)) for t in row[label]["bounds"]]
                assert lo <= actual <= hi
        assert abs(vals[0] - vals[1]) > 1e-12


def test_hermite_bounds():
    for row in r.run()["cases"]:
        mu = list(map(Q, row["seam_moments"]))
        for derivative in [False, True]:
            low, high = [r.radau(mu, x, derivative) for x in (Q(0), Q(1, 4))]
            for x in [Q(i, 128) for i in range(33)]:
                powers = [x**j for j in range(len(mu))]
                series = (
                    sum(
                        (k if derivative else 1)
                        * Q(4**k, (2 * k + 1) * r.comb(2 * k, k))
                        * x**k
                        for k in range(1, 48)
                    )
                    / 8
                )
                assert (
                    r.expectation(low, powers) <= series <= r.expectation(high, powers)
                )
