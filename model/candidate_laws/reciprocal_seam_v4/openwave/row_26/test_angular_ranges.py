"""Orientation, spherical and precision controls on the tetrahedral estimate."""

import json

import numpy as np

from . import angular_ranges as a

EXPECTED = np.array([6.0578634301, 6.0693508306, 6.0861356326])


def test_response_and_turn():
    report = a.report()
    saved = json.loads(a.OUT.read_bytes())
    turn = np.linalg.qr(np.array([[1, 2, 1], [-1, 2, 1], [0, 1, 4]]))[0]
    for item, old, target in zip(
        report["panels"], saved["panels"], EXPECTED, strict=True
    ):
        p = item["odd"]
        assert p == old["odd"]
        steps = item["steps"]
        for row, ref in zip(steps, old["steps"], strict=True):
            assert row["radius"] == ref["radius"]
            for name in ("means", "corrected_plus_minus"):
                np.testing.assert_allclose(row[name], ref[name], atol=1e-7, rtol=0)
        chord, arc, corrected = steps[-1]["combined"]
        assert abs(corrected - target) < 1e-7
        assert abs(chord - arc - 7.5) < 2e-7 and arc > corrected + 0.2
        errors = np.abs([r["means"][-1] - target for r in steps])
        assert np.all(
            (3.9 < errors[:-1] / errors[1:]) & (errors[:-1] / errors[1:] < 4.1)
        )
        factor = a.calibration(p)

        def rotated(r):
            return np.mean(
                [
                    a.survey(factor, t, a.tetra_ranges.U @ turn)[-1]["scalar"]
                    for t in (r, -r)
                ]
            )

        assert abs((4 * rotated(0.00125) - rotated(0.0025)) / 3 - target) < 2e-7
    panels = report["panels"]
    assert np.all(np.diff([p["steps"][0]["means"][-1] for p in panels]) < 0)
    results = np.array([p["steps"][2]["combined"][-1] for p in panels])
    assert max(abs(results - EXPECTED)) < 1e-5
    assert np.min(np.diff(results)) > 2 * a.combined_error(0.005)
    assert a.combined_error(0.00125) > 0.41


def test_local_sphere_correction():
    # Known exponential launches on a round S³, radius one.
    errors = []
    for r in (0.04, 0.02, 0.01):
        y = np.vstack(
            (
                [1.0, 0.0, 0.0, 0.0],
                np.column_stack((np.full(4, np.cos(r)), np.sin(r) * a.tetra_ranges.U)),
            )
        )
        j = np.array([np.column_stack((-z[1:] / z[0], np.eye(3))) for z in y])
        chord, arc, local = a.squares(y, j)
        np.testing.assert_allclose(local, chord + chord**2 / 12, rtol=1e-13)
        assert np.max(abs(arc[0, 1:] - r * r)) < 1e-16
        errors.append(np.max(abs(arc - local)))
    ratios = np.array(errors[:-1]) / errors[1:]
    assert np.all((63 < ratios) & (ratios < 65))


def test_reflected_launch():
    saved = json.loads(a.OUT.read_bytes())
    original = a.calibration(1 / 3)
    control = a.calibration(1 / 3, True)
    np.testing.assert_allclose(
        original @ original.T, control @ control.T, atol=1e-10, rtol=0
    )
    for p, old, target in zip(
        (1 / 6, 1 / 3, 1 / 2),
        saved["reflected"],
        (6.0840814, 6.0693508, 6.0549469),
        strict=True,
    ):
        z = a.panel(p, True)["steps"][-1]["combined"][-1]
        assert (
            abs(z - target) < 2e-7 and abs(z - old["steps"][-1]["combined"][-1]) < 2e-7
        )
