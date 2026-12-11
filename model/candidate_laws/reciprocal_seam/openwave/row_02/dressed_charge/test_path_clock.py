"""Recompute the finite releases from the electric and magnetic quadratures."""

import json
from fractions import Fraction
from itertools import product
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import path_clock as clock


def field_kernel(c, fields):
    """Two field steps in raw seam and face coordinates, including the phase."""
    h, kappa = clock.H, clock.KAPPA
    electric = np.eye(len(c))
    magnetic = np.eye(c.shape[1])
    bracket = np.block([[np.zeros_like(electric), c], [-c.T, np.zeros_like(magnetic)]])
    metric = np.block([[electric, -h*c/2], [-h*c.T/2, magnetic]])
    update = np.block([[electric - h*h*c@c.T, h*c], [-h*c.T, magnetic]])
    np.testing.assert_allclose(update.T @ metric @ update, metric, atol=1e-14)

    # In coordinates with quadratic energy ||X||^2, each canonical plane
    # contributes half its commutator magnitude to the vacuum variance.
    values, axes = np.linalg.eigh(metric)
    root = (axes * np.sqrt(values)) @ axes.T
    spectrum, planes = np.linalg.eigh(1j * root @ bracket @ root)
    pullback = np.linalg.solve(root, planes)
    cov = kappa / 2 * ((pullback * abs(spectrum)) @ pullback.conj().T).real
    np.testing.assert_allclose(update @ cov @ update.T, cov, atol=1e-12)
    # Each electric factor adds a scalar and a linear kick. The face factor
    # commutes with the booked field translations. Pull the second kick back.
    fixed = h * np.sum(fields**2, axis=1) / (2*kappa)
    u = h/kappa * fields @ np.eye(len(c), len(metric))
    v = u @ update
    paths = list(product(range(len(fields)), repeat=2))
    gram = np.empty((len(paths), len(paths)), complex)
    for row, (a, b) in enumerate(paths):
        for col, (x, y) in enumerate(paths):
            ordered = np.array([u[a], v[b], -v[y], -u[x]])
            net = ordered.sum(axis=0)
            phase = fixed[a] + fixed[b] - fixed[x] - fixed[y]
            phase -= kappa/2 * np.triu(ordered @ bracket @ ordered.T, 1).sum()
            gram[row, col] = np.exp(1j*phase - net @ cov @ net/2)
    return gram


class PathClock(unittest.TestCase):
    def test_side_meter(self):
        w, c, fields = clock.source()
        meter = clock.side_meter(w, c, fields)
        chart = clock.checked(clock.HERE.parents[1] / "row_30/collective-wiring.json",
                              w["wiring_sha256"])
        edges = list(map(tuple, w["edges"]))
        for i, word in enumerate(w["balanced"]["words"]):
            initial = dict(zip(edges, map(Fraction, word["field"]), strict=True))
            field = ElectricField(edges, initial, faces=chart["faces"])
            field.step()
            x, y = meter["owners"]
            reading = field.read(x, y)
            self.assertEqual(reading, -field.read(y, x))
            self.assertEqual(reading, Fraction(1 if i > clock.HOME else -1, 6))
            self.assertAlmostEqual(meter["mean_by_address"][i], reading, places=10)

    def test_all_histories(self):
        _, c, fields = clock.source()
        # A nonuniform preparation makes sign errors in the work phase visible.
        for f in (fields, fields + c[:, 1]):
            raw = field_kernel(c, f)
            result = clock.path_field(c, f, 2)
            np.testing.assert_allclose(result, raw, atol=3e-13, rtol=0)
            np.testing.assert_allclose(np.diag(result), 1, atol=1e-14)
            self.assertGreater(np.linalg.eigvalsh(result).min(), -1e-13)

    def test_one_hexagon(self):
        _, c, fields = clock.source()
        x = np.arange(-2, 4)
        analytic = np.exp(-(x[:, None]-x)**2 / (72*np.sqrt(5)))
        measured = clock.path_field(c[:, 1:2], fields, 1)
        np.testing.assert_allclose(measured, analytic, atol=1e-14, rtol=0)
        self.assertGreater(abs(clock.path_field(c, fields, 1) - measured).max(), .001)

    def test_address_predictions(self):
        _, c, fields = clock.source()
        first = clock.path_field(c, fields, 1)
        second = field_kernel(c, fields)
        report = clock.report()
        for name, gain in (("printed", 1.), ("half_charged_gain", .5)):
            data = report[name]
            p = data["probabilities"]
            for row in p.values():
                self.assertAlmostEqual(sum(row), 1., places=9)
                self.assertGreaterEqual(min(row), 0.)
            self.assertEqual(data["one_record_inertia"], 1/gain)
            self.assertGreater(data["two_record_apparent_inertia_if_field_parked"], 1/gain)
            self.assertGreater(data["third_record_reset_total_variation"], .00025)
            # Add a common rest term to every position.
            off = np.eye(6, k=1) + np.eye(6, k=-1)
            laplacian = np.diag(off.sum(axis=1)) - off
            k = expm(-1j*clock.DWELL*(gain*laplacian/2 + 17.4*np.eye(6)))
            rho = np.outer(k[:, 2], k[:, 2].conj())
            for key in ("two", "three_reset_between_rounds"):
                rho = k @ (rho * first.T) @ k.conj().T
                np.testing.assert_allclose(rho.diagonal(), p[key], atol=6e-12, rtol=0)
            for z in range(6):
                amplitudes = np.array([k[z, b]*k[b, a]*k[a, 2]
                                       for a, b in product(range(6), repeat=2)])
                value = amplitudes.conj() @ second @ amplitudes
                self.assertAlmostEqual(value, p["three"][z], places=10)

    def test_replay(self):
        self.assertEqual(json.loads(clock.RECEIPT.read_text(encoding="utf-8")), clock.report())


if __name__ == "__main__":
    unittest.main()
