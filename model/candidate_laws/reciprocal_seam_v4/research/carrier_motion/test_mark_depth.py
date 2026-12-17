"""Tests independent of the moment fit and the fitted frame matrices."""

import json

import numpy as np
from scipy.linalg import expm

from . import field_ranging
from . import mark_depth as md
from . import visit_clock as vc
from .registration import HERE


def test_pair_without_dropping_the_cross_terms():
    # Full two-qutrit reference before and after the coherent visit.
    frame, _ = vc.instruments()
    rho = np.zeros((9, 9), complex)
    for basis in frame:
        for i, p in enumerate([1 / 4, 1 / 4, 1 / 2]):
            a = basis[i]
            rho += p / 12 * np.kron((np.eye(3) + a) / 4, a)
    target = vc.EVEN / 8 + vc.ODD / 12
    gate = expm(-1j * np.pi / 2 * vc.ODD)
    for _ in range(3):
        np.testing.assert_allclose(rho, target, atol=2e-13)
        rho = gate @ rho @ gate.conj().T
    assert np.linalg.norm(target - (vc.EVEN / 7 + vc.ODD / 21)) > 0.05


def test_detector_orientation_and_gain():
    rng = np.random.default_rng(20261215)
    x = rng.normal(size=(8, 4, 2))
    rates = np.array([[0.5, 0, 0, 0.5]])
    k = md.signal(x, np.array([0, 0, 1]), rates)
    d = md.contrast(k, k)
    m = (x[:, 0] + x[:, 3]) / 2
    h = np.linalg.norm(x[:, 3] - x[:, 0], axis=1) / 2
    np.testing.assert_allclose(
        np.cosh(d),
        1 + md.square(np.column_stack([m, h])) / (2 * np.outer(h, h)),
        atol=1e-11,
    )
    u = np.array([[1 + 3j, 2], [0.5j, 1]])
    lab = (u @ k @ u.conj().T) * np.exp(rng.normal(size=(8, 1, 1)))
    np.testing.assert_allclose(md.contrast(lab, lab), d, atol=1e-10)
    assert np.linalg.matrix_rank(np.cosh(d), tol=1e-9) == 4


def test_level202_replay_and_motion():
    raw = json.loads((HERE / "mark_depth.json").read_bytes())
    fresh = md.run()
    for i, b in enumerate(fresh["records"]):
        np.testing.assert_allclose(
            b["training"], raw["records"][i]["training"], rtol=0, atol=1e-7
        )
        assert b["test_stations"] == 16575
    assert fresh["frames"]["held_out_distances"] == 14878
    assert fresh["frames"]["velocity_rank"] == 3
    assert fresh["middle_prediction"]["equal_steps"] == 15
    assert fresh["orientation"]["arrival_ranges_changed"] == 1301
    twin = fresh["orientation"]["controls"]
    np.testing.assert_allclose(
        np.array(twin["depth_square"])[:, [0, 2]], [[76, 79], [76, 75]]
    )
    assert fresh["manifest_sha256"] == raw["manifest_sha256"]
    np.testing.assert_allclose(
        fresh["clock"]["active_interval"], np.pi / (2 * np.log(1.5))
    )
    # Recover the two aperture widths without the motion report.
    np.testing.assert_allclose(
        np.array(fresh["example"]["stops"])[[0, 2], 2] ** 2, [784, 757]
    )


def test_common_calibration_vs_an_image():
    raw = json.loads((HERE / "field_ranging.json").read_bytes())
    fresh = field_ranging.run()
    np.testing.assert_allclose(
        fresh["covariance"], raw["covariance"], atol=2e-7, rtol=0
    )
    assert min(fresh["least_gram_eigenvalues"]) > 0.35
    assert fresh["held_out_pairs"] == 15
    assert fresh["max_predicted_square_error"] < 0.0003
    assert fresh["max_velocity_error_b"] < 0.0006
    for good, bad in fresh["full_and_even_only_errors"]:
        assert good < 0.0006 and bad > 0.057
    # Remove all gain information and recover ranges from measured
    # correlations with four references. Withheld entries can be absent.
    c = np.array(raw["covariance"][0])
    g = np.exp(np.linspace(-3, 3, len(c)))
    y = c * np.outer(g, g)
    ii, jj = np.triu_indices(6, 1)
    y[ii + 4, jj + 4] = np.nan
    x = field_ranging.recover(y)[0]
    np.testing.assert_allclose(
        md.square(x), md.square(field_ranging.recover(c)[0]), atol=1e-10
    )


def test_equal_charge_record_cannot_set_the_filter():
    # Visit all four leaves with the same exterior in both trials. In a
    # colour branch the other three leaves carry only background.
    from ...dynamics import Sector

    stored = json.loads((HERE / "mark_depth.json").read_text())
    controls = stored["orientation"]["controls"]
    links = np.array(controls["links"]).reshape(-1, 2).tolist()
    assert len(set(np.ravel(links))) == 8
    for a, b in links:
        for flux in (0, 1, -2):
            probes = [
                Sector([(a, b)], {a: i, b: j}, [flux])
                for i, j in [(1, 1), (2, 1), (1, 2)]
            ]
            assert len({plant.exterior for plant in probes}) == 1
            # The field is scalar on the whole sector, hence also on
            # coherent alternatives, at any number of the same visits.
            assert {tuple(f) for plant in probes for f in plant.fluxes} == {(flux,)}
            for n in (0, 1, 2):
                moves = [
                    sum(
                        prob
                        for word, prob in plant.distribution(n).items()
                        if word[plant.owners.index(b)] == 2
                    )
                    for plant in probes
                ]
                np.testing.assert_allclose(
                    moves, [0, n / 2, 1 - n / 2], atol=2e-13, rtol=0
                )
    a, b = np.array(controls["depth_square"])[:, -1]
    assert abs(a - b) / 2 == 2
