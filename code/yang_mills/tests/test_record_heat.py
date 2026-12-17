"""Independent checks of the posterior prediction and gap calculation."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal, eigvalsh
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import heat_table as table
import record_heat as color


def saved(name):
    return json.loads((ROOT / "receipts" / f"{name}.json").read_text())


def test_group_character_tensor_products():
    # Fundamental times dual, fundamental square and adjoint square.
    assert color.products({(1, 0): 1}, 1)[0, 1] == {(0, 0): 1, (1, 1): 1}
    assert color.products({(1, 0): 1}, 1)[1, 0] == {(0, 1): 1, (2, 0): 1}
    assert color.products({(1, 1): 1}, 2)[1, 1] == {
        (0, 0): 1,
        (1, 1): 2,
        (3, 0): 1,
        (0, 3): 1,
        (2, 2): 1,
    }
    # Compare a higher product against a direct Weyl determinant.
    x = np.exp(1j * np.array([0.18, 0.45, -0.63]))

    def chi(a):
        p, q = a
        return np.linalg.det(
            x[:, None] ** np.array([p + q + 2, q + 1, 0])
        ) / np.linalg.det(x[:, None] ** np.array([2, 1, 0]))

    a, b = (4, 2), (3, 5)
    val = sum(m * chi(k) for k, m in color.products({a: 1}, 8)[b].items())
    assert val == pytest.approx(chi(a) * chi(b), abs=1e-9)


def test_record_readout_and_precision():
    raw = saved("heat_square_input")
    measured, electric = color.read(raw)
    fresh, _ = color.read(color.simulate_file())
    assert max(abs(float(fresh[a] - b)) for a, b in measured.items()) < 1e-11
    ref = saved("record_heat")
    actual = color.report()
    for a, b in zip(actual["fits"], ref["fits"], strict=True):
        assert a == pytest.approx(b, rel=1e-8, abs=1e-13)
    for k in ["haar_control", "half_electric_control"]:
        assert actual[k] == pytest.approx(ref[k], rel=1e-8, abs=1e-13)
    assert ref["haar_control"]["lag"] > 0.84
    assert ref["half_electric_control"]["lag"] > 0.63
    for digits in (40, 75):
        fit = color.fit(measured, electric, 10, 262144, digits=digits)
        assert fit == pytest.approx(actual["fits"][-1], rel=1e-8, abs=1e-13)
    with pytest.raises(ArithmeticError):
        color.fit(measured, electric, 10, 262144, digits=12)
    with pytest.raises(ValueError):
        color.read({**raw, "means": {"0,0": "1"}})


def test_delayed_comparison_from_direct_evolution():
    # Different preparation size and direct, unprojected time evolution on it.
    tags = color.labels(31)
    index = {v: i for i, v in enumerate(tags)}
    edges = [
        (i, index[(p + a, q + b)])
        for i, (p, q) in enumerate(tags)
        for a, b in [(1, 0), (0, 1), (-1, 1)]
        if (p + a, q + b) in index
    ]
    adj = coo_matrix(
        (np.ones(len(edges)), tuple(zip(*edges, strict=True))), shape=(len(tags),) * 2
    ).tocsr()
    adj = adj + adj.T
    k = (
        diags([24 + (p * p + q * q + p * q + 3 * p + 3 * q) / 6 for p, q in tags])
        - 4 * adj
    )
    e, v = eigsh(k, k=2, sigma=0.0, v0=np.cos(np.arange(len(tags)) * 0.38))
    y = adj @ v[:, 0]
    y -= v[:, 0] * (y @ v[:, 0])
    direct = np.exp(e[0] / 4) * (y @ expm_multiply(-0.25 * k, y)) / (y @ y)
    fit = saved("record_heat")["fits"][-1]
    proof = saved("weak_square")["examples"][0]
    assert (
        proof["normalized_lag_quarter"][0] / 1e8
        <= direct
        <= proof["normalized_lag_quarter"][1] / 1e8
    )
    assert fit["lag"] == pytest.approx(direct, abs=4e-7)
    assert fit["repair_rate"] == pytest.approx(e[1] - e[0], abs=1e-5)


def test_angle_table_full_certificate():
    ref = saved("heat_table")
    a = table.preparation()
    w = table.unpack(saved("heat_pairs_128"))
    # Reproduce preparation, tails, and Schur bounds at all four resolutions.
    for row in ref["rows"]:
        m = row["cells"]
        raw = table.table(m, a)
        if m == 128:
            assert [[max(x, 0) for x in v] for v in raw] == w
            raw = w
        assert table.infer(raw) == row
    with pytest.raises(ArithmeticError):
        table.infer(w[:-1])
    w[0][1] += 1
    with pytest.raises(ArithmeticError):
        table.infer(w)


def test_angle_table_and_controls_by_independent_quadrature():
    m = 128
    grid = np.arange(60)
    energies, v = eigh_tridiagonal(grid * (grid + 2) + 4, -2 * np.ones(len(grid) - 1))
    gap = energies[1] - energies[0]
    lo, hi = saved("heat_table")["rows"][-1]["physical_gap"]
    assert lo / 1e8 < gap < hi / 1e8
    # Independent Haar quadrature of the prepared angle and of each output.
    t = np.pi * np.arange(1, 513) / 513
    n = np.arange(1, 330)

    def chars(x):
        return np.sin(n[:, None] * x) / np.sin(x)

    x, w = np.polynomial.legendre.leggauss(16)
    angles = np.pi * (np.arange(m)[:, None] + (1 + x) / 2) / m
    basis = chars(t)
    weights = (v[:, 0] @ basis[: len(grid)]) ** 2 * (2 / 513) * np.sin(t) ** 2
    bins = (
        (chars(angles.ravel()) * (np.sin(angles) ** 2 * w / m).ravel())
        .reshape(len(n), m, len(x))
        .sum(axis=2)
    )
    likelihood = basis.T @ (np.exp(-np.log(1024 / 1023) * (n * n - 1))[:, None] * bins)
    pair = (likelihood.T * weights) @ likelihood
    checked = np.array(table.unpack(saved("heat_pairs_128")), float) / table.GRID
    np.testing.assert_allclose(checked, pair, atol=5e-16, rtol=0)
    marginal = checked.sum(axis=1)

    def rate(w):
        return (1 - eigvalsh(w / np.sqrt(np.outer(marginal, marginal)))[-2]) / float(
            table.T0
        )

    assert rate(checked) == pytest.approx(4.482955, abs=2e-6)
    assert abs(rate(np.diag(marginal))) < 1e-10
    assert rate(np.outer(marginal, marginal)) > 500


def test_integer_schur_rounding():
    for a, b, c in [
        (50, 13, 32),
        (74, -3, 77),
        (100, -80, 10),
        (23, 40, 31),
        (1, 2, 4),
    ]:
        lower = table.positive([[a], [b, c]], False)
        upper = table.positive([[a], [b, c]], True)
        assert not lower or a * c > b * b
        assert upper or a * c <= b * b


def test_direct_full_operator_inertia_confirms_frequency_interval():
    # Compare the full half-line tridiagonal independently. Dropping the
    # crossing term -4 Re(conj(a)*b) and subtracting 2 at each endpoint
    # lowers the operator. The exterior kinetic energy alone exceeds 8.
    # Restricting trial vectors to the interior gives the opposite bound.
    n = 16
    assert n * (n + 2) > 8

    def below(level, lower):
        prior, det = 0, 1
        count = 0
        for j in range(n):
            diag = j * (j + 2) + 4 - (2 if lower and j == n - 1 else 0)
            new = (diag - level) * det - 4 * prior
            assert new != 0
            count += new * det < 0
            prior, det = det, new
        return count

    scale = 10**10
    floors = [29026595574, 72956319426]
    for i, num in enumerate(floors):
        assert below(F(num, scale), True) == i
        assert below(F(num + 1, scale), False) == i + 1
    lo, hi = saved("heat_table")["rows"][-1]["physical_gap"]
    assert lo * 100 < floors[1] - floors[0] - 1 < floors[1] - floors[0] + 1 < hi * 100
