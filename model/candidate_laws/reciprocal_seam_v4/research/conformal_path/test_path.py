"""Direct gate checks on open paths and independent finite comparison tests."""

import json
from itertools import combinations, permutations

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import exchange as ex
from .currents import pulse, ratio


def test_registered_two_holder_columns():
    for a in (1, 2):
        for b in (1, 2):
            sector = Sector([(0, 1)], {0: a, 1: b}, [0])
            start = sector.launch()
            output = ex.A * start + ex.B * start[sector.swaps[0]]
            np.testing.assert_allclose(sector.evolve(1), output, atol=1e-14)
            assert sector.words[sector.swaps[0, 0]] == ex.SWAP[a, b]


def test_common_modular_calibration():
    # Average the uniform matrix and the uniform symmetric subspace on four holders.
    eye = np.eye(16)
    sym = np.zeros_like(eye)
    for k in range(5):
        idx = [j for j in range(16) if j.bit_count() == k]
        sym[np.ix_(idx, idx)] = 1 / len(idx)
    rho = eye / 32 + sym / 10
    for perm in [(0, 1, 2, 3), (1, 2, 0, 3), (2, 3, 0, 1)]:
        sig = rho.reshape((2,) * 8).transpose(perm + tuple(j + 4 for j in perm))
        pair = np.trace(sig.reshape(4, 4, 4, 4), axis1=1, axis2=3)
        swap = np.eye(4)[[0, 2, 1, 3]]
        assert np.trace(pair @ (np.eye(4) - swap) / 2) == pytest.approx(1 / 8)
        d, v = np.linalg.eigh(pair)
        tau = -np.pi / (2 * np.log(7 / 3))
        turn = (v * np.exp(-1j * tau * np.log(d / d[-1]))) @ v.T
        np.testing.assert_allclose(turn, ex.A * np.eye(4) + ex.B * swap, atol=2e-15)


def test_crossing():
    basis = []
    for t, sign in ((ex.T_PLUS, 1), (ex.T_MINUS, -1)):
        w, z, mu = ex.mode(t)
        basis.append(np.array([1, w]) / np.hypot(1, abs(w)))
        assert z == pytest.approx(-1)
        assert mu**2 / z == pytest.approx(-1j)
        _, zz, mm = ex.mode(t + 1e-6)
        assert -np.angle((mm / mu) ** 2 * z / zz) / np.angle(zz / z) == pytest.approx(
            sign * ex.SPEED, abs=1e-6
        )
    assert abs(np.vdot(*basis)) < 1e-14


def bethe(points, ts):
    # Scalar factors attached to inversions of ordered wave labels.
    result = 0j
    for order in permutations(range(len(ts))):
        amp = 1
        for j, label in enumerate(order):
            w, z, _ = ex.mode(ts[label])
            cell, bit = divmod(points[j], 2)
            amp *= z**cell * w**bit
            for prev in order[:j]:
                if prev > label:
                    amp *= ex.scattering(ts[label], ts[prev])
        result += amp
    return result


@pytest.mark.parametrize(
    "ts", [(0.31,), (-0.3, 0.8), (-0.6, 0.2, 1.3), (-1.1, -0.4, 0.7, 1.4)]
)
def test_all_collisions(ts):
    # Compare all interior positions after one real two-layer sweep, including two
    # simultaneous collisions. End data in the input provide a causal buffer.
    n = 10
    edges = [(j, j + 1) for p in (0, 1) for j in range(p, n - 1, 2)]
    sector = Sector(edges, {j: 1 + (j < len(ts)) for j in range(n)}, [0] * (n - 1))
    coords = [tuple(i for i, x in enumerate(w) if x == 2) for w in sector.words]
    v = np.array([bethe(x, ts) for x in coords])
    v /= np.linalg.norm(v)
    u = sector.evolve(2, v)
    inside = [k for k, x in enumerate(coords) if min(x) >= 2 and max(x) < n - 2]
    phase = np.prod([mu**2 / z for _, z, mu in map(ex.mode, ts)])
    assert np.linalg.norm(v[inside]) > 0.01
    np.testing.assert_allclose(u[inside], phase * v[inside], atol=2e-13)


def test_pair_reduction():
    n = 8
    edges = [(j, j + 1) for p in (0, 1) for j in range(p, n - 1, 2)]
    sector = Sector(edges, {j: 1 + (j < 2) for j in range(n)}, [0] * (n - 1))
    i, j = np.transpose([np.where(np.array(w) == 2)[0] for w in sector.words])
    rng = np.random.default_rng(12)
    v = rng.normal(size=len(i)) + 1j * rng.normal(size=len(i))
    v /= np.linalg.norm(v)
    pair = np.zeros((n, n), complex)
    pair[i, j] = pair[j, i] = v
    for step in range(8):
        ex.visit(pair, step % 2)
        np.testing.assert_allclose(pair[i, j], sector.evolve(step + 1, v), atol=1e-13)


def test_phase_control():
    data = json.loads((ex.HERE / "collision.json").read_text())
    for arm in ("registered", "determinant"):
        assert ex.collision(8, arm == "determinant") == pytest.approx(
            data[arm][0], abs=1e-10
        )
    assert all(x["pair_hit"] > 0.96 for arm in data.values() for x in arm)
    assert data["registered"][-1]["error_to_v4"] < 0.0002
    assert data["determinant"][-1]["in_phase"] < 0.001


def test_exterior_power():
    # Independent fixed-filling second quantization through the full six-mode matrix.
    k = 3
    h = pulse([0, 1, 3, 4], [1, 1, -1, -1], 0.4, 24, k)
    states = list(combinations(range(2 * k), k))
    mat = np.zeros((len(states),) * 2, complex)
    for j, s in enumerate(states):
        for pos, x in enumerate(s):
            rest = s[:pos] + s[pos + 1 :]
            for y in range(2 * k):
                if y in rest:
                    continue
                row = tuple(sorted(rest + (y,)))
                mat[states.index(row), j] += (-1) ** (pos + row.index(y)) * h[y, x]
    expect = abs(expm(-1j * mat)[0, 0]) ** 2
    assert ratio(0.4, 24, k)["four"] == pytest.approx(expect, abs=1e-13)


def test_held_four_point():
    data = json.loads((ex.HERE / "four.json").read_text())
    assert ratio(0.4, 24, 64) == pytest.approx(data["ratios"][0], abs=1e-11)
    assert data["empty"]["measured"] == 1
    assert abs(data["ratios"][-1]["measured"] - 1 / 8) < 0.006
