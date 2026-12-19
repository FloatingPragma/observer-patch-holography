"""Check radial weights, likelihood enclosures and dipole comparisons on deliveries."""

import json
from itertools import product

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import ncx2

from ..passage import read
from ..shell import depth
from . import action, archive, balance, blind, diamond, late, late_check


def _saved(name):
    return json.loads((archive.HERE / (name + ".json")).read_bytes())


def _compare(actual, expected):
    if isinstance(expected, dict):
        assert expected.keys() == actual.keys()
        for k in expected:
            _compare(actual[k], expected[k])
    elif isinstance(expected, list):
        for a, b in zip(actual, expected, strict=True):
            _compare(a, b)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=1e-8, abs=1e-8)
    else:
        assert actual == expected


def test_replay():
    for module in (action, diamond, late, balance):
        _compare(module.report(), _saved(module.__name__.rsplit(".", 1)[1]))


def _profiles(nu):
    # The last two columns are the two separately dipole-normalized
    # endpoint weights (1-r)^2 and r(1-r).
    return np.column_stack(
        [
            np.ones_like(nu),
            (nu + 1) / 2,
            5 * (nu + 1) / (2 * (2 * nu + 3)),
            5 / (2 * nu + 3),
            5 * (2 * nu + 1) / (3 * (2 * nu + 3)),
        ]
    )


def _contains(intervals, x):
    return any(a <= x <= b for a, b in intervals)


@pytest.mark.parametrize("level", ["L3", "L2"])
def test_fraction_and_meter_bounds(level):
    panel = _saved("action")["panels"][level]
    keys = list(panel["starts"])
    basis = blind.basis(keys[0])[1]
    shapes = _profiles(basis[6])
    np.testing.assert_allclose(
        action.coefficients(basis[6]), shapes, atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(action.integrate(basis[6]), shapes, atol=1e-9, rtol=0)
    assert np.all((shapes[:, 2] >= 1) & (shapes[:, 2] <= 1.25))
    hands, meters, signs = [], [], []
    for key in keys:
        info, tape = archive.inputs(key)
        rows = read.select(info, tape["lab"])
        h, se = depth.predict(info, tape, rows, basis)
        hands.append(h)
        meters.append((float(h.gain[0]), se))
        answers = archive.answers(key)
        signs.extend(answers[r["t"] - 1, r["j"]] for r in rows)
    sample = depth.Hand(
        *(
            np.concatenate([getattr(h, label) for h in hands])
            for label in ("base", "interference", "weight", "gain")
        ),
        basis[6],
    )
    y = np.array(signs)[:, None]
    assert len(y) == panel["n"] and np.isin(y, [-1, 1]).all()
    ref = sample.positive(sample.weight.sum(1)[:, None])
    observed = np.where(y == 1, ref, 1 - ref)
    for name, cols in (("ordinary", (0, 1)), ("quadratic", (3, 4))):
        model = action.Fit(sample, signs, meters, name)
        region = panel[name]
        phases = sample.weight @ shapes[:, cols]

        def score(f, g):
            # Mix the two directly integrated phases and sum the individual
            # Gaussian meter penalties without the pooled sufficient statistics.
            angle = g * (phases[:, :1] * (1 - f) + phases[:, 1:] * f)
            p = sample.positive(angle)
            q = np.where(y == 1, p, 1 - p)
            penalty = sum(((g - a) ** 2 - (1 - a) ** 2) / (2 * s**2) for a, s in meters)
            return np.log((observed - 1e-7) / (q + 1e-7)).sum(0) + penalty

        f = np.array([0, 0.045, 0.33, 0.61, 0.75, 0.9, 1.0])
        g = np.linspace(model.g - model.radius, model.g + model.radius, len(f))
        for df, dg in ((0, 0), (0.001, 0.003), (0.065, 0.10)):
            lower, witness = model.bounds(f, g, df, dg)
            for a, b in product((-1, 0, 1), repeat=2):
                value = score(f + a * df, g + b * dg)
                assert np.all(lower <= value + 1e-9)
                if b == 0:
                    assert np.all(value <= witness + 1e-9)
        # Retain every accepted sampled point. Find actual gain witnesses at
        # both ends and the midpoint of each certified inner interval.
        grid = np.linspace(model.g - model.radius, model.g + model.radius, 301)
        for fraction in np.linspace(0, 1, 81):
            if score(fraction, grid).min() <= action.LIMIT:
                assert _contains(region["possible"], fraction)
        for left, right in region["inside"]:
            for fraction in (left, (left + right) / 2, right):
                j = int(score(fraction, grid).argmin())
                opt = minimize_scalar(
                    lambda z: score(fraction, z)[0],
                    method="bounded",
                    bounds=(grid[max(0, j - 1)], grid[min(len(grid) - 1, j + 1)]),
                )
                assert opt.success and opt.fun <= action.LIMIT
        # Even perfect sign predictions cannot compensate for the meter outside.
        best = np.log((observed - 1e-7) / (1 + 1e-7)).sum()
        assert (
            best + model.precision * model.radius**2 / 2 - model.offset > action.LIMIT
        )
    assert not panel["plain_possible"] and panel["diamond_possible"]


def test_separated_phase_peaks():
    # A fixed-gain period of 1/6 in the ordinary family, with a tight meter.
    h = depth.Hand(
        np.array([0.5]),
        np.array([0.49 + 0j]),
        np.array([[0, 12 * np.pi]]),
        np.array([1.0]),
        np.array([1.0, 3.0]),
    )
    h = depth.Hand(
        *(
            np.repeat(getattr(h, key), 10, axis=0)
            for key in ("base", "interference", "weight", "gain")
        ),
        h.nu,
    )
    model = action.Fit(h, [1] * 10, [(1.0, 0.001)], "ordinary")
    cover = model.project()
    for j in range(7):
        assert _contains(cover["inside"], j / 6)
    for j in range(6):
        assert not _contains(cover["possible"], (j + 0.5) / 6)


def _orientation():
    return np.linalg.qr(
        np.array([[1.0, 2.0, -4.0], [2.0, -5.0, 3.0], [3.0, 7.0, 1.0]])
    )[0]


def test_dipole_and_complement():
    key = "L3-1573001"
    info, tape = archive.inputs(key)
    frame = blind.basis(key)[1]
    x, g = diamond.band(info, frame)
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    reads = diamond.measure(x, y @ g)
    rotation = _orientation()
    _compare(diamond.measure(x @ rotation, y @ g @ rotation), reads)
    complement = y - (y @ g) @ g.T
    assert np.linalg.norm(complement) > 1
    _compare(diamond.measure(x, (y + 7 * complement) @ g), reads)
    shifted = diamond.measure(x, (y + np.linspace(-4, 5, y.shape[1])) @ g)
    for key in ("varying", "difference", "isotropic"):
        _compare(shifted[key], reads[key])
    assert abs(shifted["stacked"]["measured"] - reads["stacked"]["measured"]) > 0.01
    with pytest.raises(ValueError, match="unresolved"):
        diamond.contrast(np.zeros_like(x), y @ g)


@pytest.mark.parametrize("key", ["L3-1573001", "L3-1573002", "L3-1573003"])
def test_late_intervals_and_balanced_contrast(key):
    ref = _saved("late")["starts"][key]
    with np.load(late.ROOT / (key + ".npz")) as data:
        x, y, rest = data["signal"], data["meters"], data["other"]
    n = len(x)
    assert ref["first"] == 22 and ref["last"] == archive.cases()[key]["writes"] - 1
    order = np.argsort((x**2).sum(1), kind="stable")
    k = n // 4
    for label, idx in (("low", order[:k]), ("high", order[-k:])):
        group = ref[label]
        np.testing.assert_array_equal(22 + idx, group["labels"])
        late_check._interval(group["measured"], np.sum(y[idx] ** 2), 3 * k, k)
        late_check._interval(group["complement"], rest[idx].sum(), (1920 - 3) * k, k)
        assert (
            group["measured"]["lower"]
            <= group["predicted"]
            <= group["measured"]["upper"]
        )
    late_check._interval(
        ref["varying"], np.sum(diamond.centered(y) ** 2), 3 * (n - 1), n
    )
    r = ref["positive_below"]
    if r > 0:
        assert ref["lower"] - ref["penalty"] * (r / 2) ** ref["exponent"] > 0
        assert ref["lower"] - ref["penalty"] * ((1 + r) / 2) ** ref["exponent"] < 0
    else:
        assert ref["lower"] <= 0

    w, alpha, error = balance.weights(x)
    assert error < 1e-9 and alpha > 0
    a = _orientation()
    b = np.array([4.0, -3.0, 2.0])
    np.testing.assert_allclose(balance.weights(x @ a + b)[0], w, atol=1e-10)
    estimate = balance.mean_square_gap(x, y)
    _compare(balance.mean_square_gap(x @ a + b, y @ a - b), estimate)
    # The Frobenius norm tolerates an independent detector rotation. The
    # trace needs a shared basis.
    different = balance.mean_square_gap(x, y @ a)
    for name in ("norm", "matrix_floor", "residual"):
        _compare(different[name], estimate[name])
    assert abs(different["estimate"] - estimate["estimate"]) > 1e-3
    G = np.array([[1.0, 2.0, 3.0], [2.0, 1.0, -4.0], [1.0, 2.0, -1.0]])
    assert w @ np.sum((x @ G + b) ** 2, axis=1) == pytest.approx(
        alpha * np.sum(G**2), abs=1e-9
    )
    # Adversarial nonlinear response. Preserve directions but normalize every
    # predicted length, erasing the signed contrast exactly up to roundoff.
    fixed = x / np.linalg.norm(x, axis=1)[:, None]
    assert np.sum(x * fixed) > 0
    assert abs(w @ (fixed**2).sum(1)) < 1e-10
    with pytest.raises(ValueError, match="unresolved moments"):
        balance.weights(fixed)


def test_interval_quantiles():
    # Deterministic coverage check immediately inside and outside both tails.
    for n in (13, 150):
        for cost in (0.05, 1.5, 80.0):
            df = 3 * n
            for frac in (
                0.5 * late.TAIL,
                2 * late.TAIL,
                0.5,
                1 - 2 * late.TAIL,
                1 - 0.5 * late.TAIL,
            ):
                v = ncx2.ppf(frac, df, 4 * n * cost)
                interval = late.interval(3 * v, df, n)
                inside = interval["lower"] <= cost <= interval["upper"]
                assert inside == (late.TAIL < frac < 1 - late.TAIL)
