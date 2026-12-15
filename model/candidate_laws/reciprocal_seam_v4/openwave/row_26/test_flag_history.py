"""Independent complex replay including arbitrary inputs and a change of instrument."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import flag_history as h


def at(op, site):
    pieces = [np.eye(3)] * 3
    pieces[site] = op
    return np.kron(np.kron(*pieces[:2]), pieces[2])


def swaps():
    words = np.array(list(np.ndindex((3, 3, 3))))

    def swap(i, j):
        reverse = words.copy()
        reverse[:, [i, j]] = words[:, [j, i]]
        return np.eye(27)[reverse @ [9, 3, 1]]

    return swap(0, 1), swap(1, 2), swap(0, 2)


def test_change_detector_and_dephasing():
    record = h.report()
    assert json.loads(h.OUT.read_bytes()) == json.loads(json.dumps(record, default=str))
    a, b, c = swaps()
    eye = np.eye(27)
    trans = (eye + 1j * b) @ (eye + 1j * a) / 2
    sym = (eye + a + b + c + a @ b + b @ a) / 6
    alt = (eye - a - b - c + a @ b + b @ a) / 6
    mix = eye - sym - alt
    np.testing.assert_allclose(
        h.D60 / 60, -sym / 15 + mix / 12 - 2 * alt / 3, atol=1e-15
    )
    assert np.trace(h.D60) == 0
    # Rotate the class flag and propagate both outcomes. Ignoring the middle
    # answer means summing two coherent blocks, not deleting the trial.
    ray = np.array([1, 1j, 2]) / np.sqrt(6)
    flags = [at(np.outer(ray, ray.conj()), i) for i in range(3)]
    for read in (True, False):
        (k, slope), data = h.tables(read)
        middle = (flags[1], eye - flags[1]) if read else (eye,)
        for i, u in enumerate(flags):
            for j, v in enumerate(flags):
                for f, p in enumerate((eye - u, u)):
                    for t, q in enumerate((eye - v, v)):
                        effects = [
                            q @ (eye + 1j * b) @ m @ (eye + 1j * a) @ p / 2
                            for m in middle
                        ]
                        effect = sum(op.conj().T @ op for op in effects)
                        for jdx, rho in enumerate((eye / 27, h.D60 / 60)):
                            assert np.trace(rho @ effect) == pytest.approx(
                                float(data[i][j][jdx][f][t]), abs=1e-14
                            )
        assert np.allclose(
            np.array(k, float), [[0.5, 0.25, 0.25], [0.5, 0.25, 0.25], [0, 0.5, 0.5]]
        )
        assert np.array_equal(
            np.array(slope, float),
            np.outer([-1, 1, 0], [0, 1, -1]) * (0 if read else 9 / 16),
        )
    np.testing.assert_allclose(trans @ trans.conj().T, eye)


def test_twelve_rays_without_source_assumptions():
    a, b, c = swaps()
    eye = np.eye(27)
    u = (eye + 1j * b) @ (eye + 1j * a) / 2
    z = np.arange(3)
    rays = list(np.eye(3))
    rays.extend(
        np.exp(2j * np.pi * (k * z * z + offset * z) / 3) / np.sqrt(3)
        for k in z
        for offset in z
    )
    m = np.zeros((3, 3, 27, 27), complex)
    for ray in rays:
        r = [at(np.outer(ray, ray.conj()), j) for j in range(3)]
        for i, p in enumerate(r):
            for j, q in enumerate(r):
                target = u.conj().T @ q @ u
                m[i, j] += (p + target - p @ target - target @ p) / 12
    w = 4 * m[0, 1] - 2 * m[2, 0]
    sigma = 9 * eye - 12 * m[0, 0] - 6 * m[2, 0] - 12 * m[2, 1]
    np.testing.assert_allclose(w, (2 * eye - a @ b - b @ a) / 4, atol=3e-15)
    np.testing.assert_allclose(sigma, a + b + c, atol=1e-14)
    # A fixed-axis centre comparison alone need not equal the averaged one.
    e = h.FLAGS[1]
    f = e - u.conj().T @ e @ u
    assert np.max(np.abs(f @ f - m[1, 1])) > 0.1


def test_entire_gain_matrix_and_held_remote():
    cases = json.loads(h.OUT.read_bytes())["high_minus_low"]
    ref = json.loads(h.trials.OUT.read_bytes())["trials"]
    for key, signal in cases.items():
        base, slope = (np.array(t, float) for t in h.tables()[0])
        for group, (region, change) in enumerate(signal.items()):
            flip = F(ref[key]["high_minus_low"]["remote_flip_pass"][group])
            mismatch = F(change["central_mismatch"])
            assert F(change["outer_mismatch"]) == mismatch
            assert 6 * mismatch == 5 * flip
            assert F(change["determinant"]) == -F(9, 4) * mismatch
            assert F(change["middle_recorded_mismatch"]) == 0
            assert region in ("HGI", "FBA")
            dw = -4 * float(mismatch)
            lo, hi = base - dw / 2 * slope, base + dw / 2 * slope
            np.testing.assert_allclose(lo @ lo.T, hi @ hi.T, atol=1e-15)
            np.testing.assert_allclose(lo.T @ lo, hi.T @ hi, atol=1e-15)
            assert np.linalg.det(hi) - np.linalg.det(lo) == pytest.approx(
                float(F(change["determinant"])), abs=1e-15
            )
            assert min(hi.min(), lo.min()) >= 0
            if dw:
                assert np.linalg.det(hi) * np.linalg.det(lo) < 0
