"""Check the spherical bound, the sealed windows and arbitrary reference changes."""

from fractions import Fraction
import json
from math import factorial
import numpy as np
import pytest
from scipy.linalg import eigvalsh
from scipy.stats import ncx2

from . import free_zero as f, late


def data():
    with np.load(late.ROOT / "L3-1573003.npz") as stream:
        return stream["signal"], stream["meters"]


def test_original_windows():
    result = f.report()
    saved = json.loads((late.HERE / "free_zero.json").read_bytes())
    prior = json.loads((late.HERE / "late.json").read_bytes())
    assert result["late_export"] == prior["archive"] == saved["late_export"]
    for key, n in zip(f.KEYS, [600, 53, 1378], strict=True):
        row = result["starts"][key]
        assert row["n"] == n and row["first"] == 22 and row["last"] == n + 21
        old = prior["starts"][key]["varying"]
        upper = row["centered_power_upper"]
        assert upper == pytest.approx(12 * old["upper"], abs=1e-10)
        assert ncx2.cdf(old["statistic"], 3 * (n - 1), n * upper / 3) == pytest.approx(
            f.ALPHA, abs=1e-11
        )
        for name in ("main", "range_checks", "guard_checks"):
            a, b = row[name], saved["starts"][key][name]
            for x, y in zip(np.atleast_1d(a), np.atleast_1d(b), strict=True):
                assert x == pytest.approx(y, abs=1e-10)
        assert row["main"]["below_one_percent"] == (n == 1378)
    assert row["main"]["z"] > 7.10
    assert row["leverage"] + f.GUARD < 0.227
    assert row["main"]["family"] <= 0.003405
    assert all(t["z"] > 7.10 for t in row["guard_checks"])


def test_modified_export_is_rejected(monkeypatch):
    original = f.archive.digest

    def different(path):
        return "invalid" if path.suffix == ".npz" else original(path)

    monkeypatch.setattr(f.archive, "digest", different)
    with pytest.raises(ValueError, match="changed measurements"):
        f.report()


def test_arbitrary_static_shifts_and_an_independent_projection():
    x, y = data()
    a = f.check(x, y)
    rotate = np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1.0]])
    b = f.check(x[:, ::-1] + [3, 95, -14], y @ rotate + [127, -103, 7])
    assert a["main"] == pytest.approx(b["main"], abs=1e-9)
    design = np.column_stack([x, (x * x).sum(1)])
    c = np.linalg.svd(design - design.mean(0), full_matrices=False)[0]
    u = y - y.mean(0)
    m = c.T @ np.column_stack([(u * u).sum(1), -2 * u])
    np.testing.assert_allclose(m.T @ m, a["gram"], rtol=0, atol=1e-7)
    for d in [[0, 0, 0], [1, -2, 3], [-10, 0.25, 4]]:
        np.testing.assert_allclose(
            c.T @ ((u - d) ** 2).sum(1), m @ np.r_[1, d], rtol=0, atol=1e-9
        )
    b = a["main"]["mean_radius"]
    a0 = 54 + 12 * (a["centered_power_upper"] + f.GUARD + f.DELTA + b * b)
    h = (1 + b * np.sqrt(12 / a0)) * np.diag([a0, 12, 12, 12])
    s = np.sqrt(eigvalsh(m.T @ m, h)[0])
    assert s - f.GUARD == pytest.approx(a["main"]["singular_lower"], abs=1e-10)


def test_constant_norm_with_varying_directions():
    x, _ = data()
    # Deterministic reader control with an unknown centre. No simulated evidence.
    moving = 7 * x / np.linalg.norm(x, axis=1, keepdims=True)
    assert np.linalg.norm(moving - moving.mean(0)) > 20
    result = f.check(x, moving + [70, -900, 641])
    assert result["main"]["z"] == 0
    assert result["main"]["family"] == 1
    with pytest.raises(ValueError, match="rank-deficient"):
        f.check(np.zeros_like(x), moving)


def test_rational_tail_bound():
    # At r=7.10 and L=.227 bound the exponential by a positive Taylor sum
    # with the rest dominated by a geometric tail, entirely over rationals.
    floor = Fraction(734846, 100000)
    assert floor**2 < 54
    t, leverage, r = Fraction(5, 2), Fraction(227, 1000), Fraction(71, 10)
    assert t == f.TILT and f.TERMS == 15
    exponent = t * t / (2 * (1 - 6 * leverage * t / floor))
    first = sum(exponent**k / factorial(k) for k in range(31))
    assert 0 < exponent < 32
    numerator = first + exponent**31 / factorial(31) / (1 - exponent / 32)
    denominator = sum(
        ((t * r) ** 2 / 4) ** k / (factorial(k) * factorial(k + 1)) for k in range(15)
    )
    assert numerator / denominator < Fraction(635, 1000000)
    assert f.tail(7.10, 0.227) <= float(numerator / denominator)
    assert f.tail(7.10, 1) == 1
