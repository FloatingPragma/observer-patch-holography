"""Cross-check the exact route expansion, the independent probes and both decoders."""

import json
import sys
from fractions import Fraction as F
from math import pi, prod, sin
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import colour_probe as probe
import colour_returns as cr
import route_inference as ri


def test_cube_controls():
    x = (0, 1, 1, 1, 1, 5)
    signs = (1,) * 5
    assert cr.plus(cr.CUBE, x, signs) == F(1889569, 3779136)
    assert cr.plus(cr.CUBE, (0, 0, 0, 0, 0, 4), signs) == F(1, 2)
    assert cr.plus(cr.split_edge(cr.CUBE), x, signs) == F(1, 2)
    for j in range(5):
        s = list(signs)
        s[j] = -1
        assert cr.plus(cr.CUBE, x, s) == F(1889567, 3779136)
        s[j] = 0
        assert cr.plus(cr.CUBE, x, s) == F(1, 2)


def test_interference_and_normalization():
    # Change the basis between the two private paths by a nondiagonal
    # SU(3) rotation. Every observer's final probability is unchanged.
    frame = np.array([[0.8, 0.6j, 0], [0.6j, 0.8, 0], [0, 0, 1]])
    for k in range(9):
        x = k * pi / 8
        mass, p = probe.strip(x, frame=frame)
        coeff = cr.signed_mean(cr.STRIP, (0, 0, k), (1, 1))
        expected = sum(float(c) * np.exp(1j * pi * j / 8) for j, c in enumerate(coeff))
        assert mass == pytest.approx(1, abs=2e-14)
        assert expected == pytest.approx(2 * p - 1, abs=2e-14)
        assert expected == pytest.approx(sin(3 * x) ** 2 / 324, abs=2e-14)
    for a, b in [(0.11, 1.3), (-1, 0), (-pi / 4, pi / 4)]:
        mass, p = probe.strip(pi / 6, a, b)
        assert mass == pytest.approx(1, abs=2e-14)
        assert p == pytest.approx(0.5 + sin(2 * a) * sin(2 * b) / 648, abs=2e-14)


def test_sector_costs_and_actual_contact():
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    t = (np.eye(9) + 1j * swap) / (1 + 1j)
    two = sum(2 * np.kron(g, g) for g in probe.generators())
    assert np.allclose(t @ t, swap)
    assert np.allclose(two, swap - np.eye(9) / 3)
    x = 4 * pi / 9
    assert probe.return_probability(x) == pytest.approx(49 / 81)
    equal = probe.shared_rotation(False, False, x)
    assert abs(np.trace(equal) / 9) ** 2 == pytest.approx(1 / 3)


def test_fixed_amplitude_preparation():
    # One common rotation works for every incidence class.
    theta = pi / 30
    state = np.array([sin(theta), np.cos(theta)])
    assert 0 < 9 * state[0] < 1
    iterate = (2 * np.outer(state, state) - np.eye(2)) @ np.diag([-1, 1])
    assert np.allclose(np.linalg.matrix_power(iterate, 7) @ state, [1, 0])


def test_delayed_recovery_and_ambiguity():
    records = {x: ri.terminal(cr.CUBE, x) for x in ri.experiments(6)}
    assert len(records) == 21
    rows, scale, separation = ri.infer(records, 6, 4)
    assert scale == F(1, 18**5)
    assert separation > F(305, 10**13)
    e = F(152, 10**13)
    noisy = {x: y + (-1) ** i * e for i, (x, y) in enumerate(records.items())}
    assert ri.infer(noisy, 6, 4, e)[0] == rows
    with pytest.raises(ValueError):
        ri.infer(records, 6, 4, F(1, 10**6))
    missing = {x: ri.terminal(cr.split_edge(cr.CUBE), x) for x in records}
    with pytest.raises(ValueError):
        ri.infer(missing, 6, 4)
    # A detector with different neighbours. The input order of the
    # first five is chosen so every pulse has a later neighbour.
    relabel = (5, 4, 1, 3, 2, 0)
    faces = tuple(cr.CUBE[i] for i in relabel)
    second = {x: ri.terminal(faces, x) for x in records}
    actual = ri.matrix(ri.infer(second, 6, 4)[0])
    reference = ri.matrix(rows)
    assert actual == [[reference[i][j] for j in relabel] for i in relabel]


def test_genus_and_nonuniform_delays():
    def v(i, j):
        return (i % 3) * 3 + (j % 3)

    faces = cr.graph(
        *[
            (v(i, j), v(i + 1, j), v(i + 1, j + 1), v(i, j + 1))
            for i in range(3)
            for j in range(3)
        ]
    )
    x = (0, 1, 2, 4, 5, 7, 8, 10, 13)
    actual = ri.terminal(faces, x)
    # The square periodic mesh has genus one and four neighbours per face.
    factors = []
    for i in range(8):
        neighbours = [j for j in range(i + 1, 9) if i // 3 == j // 3 or i % 3 == j % 3]
        factors.append(ri.phase(sum(x[j] - x[i] for j in neighbours))[1])
    expected = prod(factors) * F(1, 9 * 18**8)
    assert expected != 0
    assert actual == expected


def test_saved_records_and_shared_control():
    for name, source in [
        ("colour_returns", cr),
        ("colour_probe", probe),
        ("route_inference", ri),
    ]:
        saved = json.loads((ROOT / "receipts" / f"{name}.json").read_text())
        actual = json.loads(json.dumps(source.report()))
        if name == "colour_probe":
            for key, values in saved["strip"].items():
                assert actual["strip"][key] == pytest.approx(values, abs=1e-12)
            assert actual["character_return_at_4pi_over_9"] == pytest.approx(
                saved["character_return_at_4pi_over_9"], abs=1e-12
            )
        elif name == "route_inference":
            for key, row in (
                ("family_error_bound", "observer_10"),
                ("modular_interval", "observer_10"),
                ("smallest_exclusion_residual", "observer_1"),
            ):
                assert actual[row].pop(key) == pytest.approx(
                    saved[row].pop(key), rel=1e-12, abs=1e-21
                )
            assert actual == saved
        else:
            assert actual == saved
    result = ri.report()
    assert result["observer_1"]["incidences"] == result["observer_10"]["incidences"]
    assert result["observer_10"]["family_error_bound"] < 1.89e-7
    assert result["terminal_check"]["independent_contraction"] == "1889569/3779136"
    with pytest.raises(ValueError):
        ri.pair_decode({}, 6, 512, 0.14)


def test_modular_calibration_and_trial_labels():
    target = 4 * pi / 9
    assert ri.advance(2, 1, -target / np.log(2)) == pytest.approx(target)
    assert ri.advance(3, 1, -target / np.log(3)) == pytest.approx(target)
    with pytest.raises(ValueError):
        ri.advance(1, 1, -target)
    records = ri.report()["observer_10"]
    for pair in records["simulated_returns"]:
        assert len(pair["bits"]) == records["trials_per_pair"]
        assert set(pair["bits"]) <= {"1", "0"}
        assert pair["bits"].count("1") == pair["count"]
