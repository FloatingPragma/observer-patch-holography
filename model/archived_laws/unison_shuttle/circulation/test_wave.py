"""Late receiver 79. Independent spatial pencil, constrained temporal fits and inversion."""

import json

import numpy as np
from scipy.linalg import helmert, solve
from scipy.stats import norm

from ..rest import one
from ..rest.test_rest import PIN
from . import ball, wave
from .test_volume import receiver

FRESH = "47a9af712d0b2a00d013a0a4df1891bbb4971887fdf8b1021b52b722f122e4fe"


def pencil():
    # All deliveries verify the same canonical L1 faces and permanent addresses.
    info = one.load(one.KEY, 79)[0]
    M, N, C, _, _ = ball.fan(info)
    L = np.linalg.cholesky(N)
    X = L.T @ C
    spectrum, frame = np.linalg.eigh(X @ np.linalg.solve(M, X.T))
    assert np.count_nonzero(spectrum > 1e-9) == 41
    rates = spectrum[-41:]
    left = L @ frame[:, -41:]
    groups = np.split(np.arange(41), np.flatnonzero(np.diff(rates) > 1e-9) + 1)
    assert len(groups) == 11
    for ids in groups:
        # Basis invariance of column normalization holds within each repeated
        # eigenvalue. Modes from distinct blocks can have correlated errors.
        gram = left[:, ids].T @ left[:, ids]
        scale = gram.trace() / len(ids)
        np.testing.assert_allclose(gram, scale * np.eye(len(ids)), atol=1e-12, rtol=0)
        left[:, ids] /= np.sqrt(scale)
        rates[ids] = rates[ids].mean()
    assert np.max(abs(left.T @ left - np.eye(41))) > 0.01
    return C, np.linalg.solve(M, C.T @ N), rates, left, groups


def contrast(y, drive, pencil, g, z):
    C, induction, rates, left, groups = pencil
    n = len(drive)
    target = drive @ left
    # Solve in a basis of zero-sum weights, separately per repeated rate.
    H = helmert(n)
    eye = np.eye(n + 2)
    middle = eye[1:-1]
    diff = np.diff(eye, n=2, axis=0)
    coeff = np.empty_like(target)
    for group in groups:
        op = H @ (diff + g * rates[group[0]] * middle)
        coeff[:, group] = H.T @ solve(op @ op.T, H @ target[:, group], assume_a="pos")
    direct = np.column_stack(
        [wave.temporal(x, g * r - 2) for x, r in zip(target.T, rates, strict=True)]
    )
    assert np.linalg.norm(direct - coeff) <= 1e-8 * max(1, np.linalg.norm(coeff))
    weights = coeff @ left.T
    # Evaluate the physical curl in the original basis, and form all noise
    # products on the original time series, before any spatial projection.
    rotated = (weights @ C) @ induction
    a = np.sum((diff @ y - drive) * weights)
    b = np.sum((middle @ y) * rotated)
    p = diff.T @ weights
    q = middle.T @ rotated
    var = 3 * np.array([np.sum(p * p), 2 * np.sum(p * q), np.sum(q * q)])
    poly = np.convolve([a, b], [a, b]) - z * z * var
    return dict(mean=[a, b], variance=var, poly=poly)


def intersect(polys, slack=0.0):
    # Directly intersect sublevel intervals on the positive ray, without
    # compactification. Optionally relax all three scaled coefficients.
    accepted = [(0.0, np.inf)]
    for row in polys:
        a, b, c = np.array(row) / max(abs(np.array(row))) - slack
        disc = b * b - 4 * a * c
        if disc < 0:
            if c > 0:
                return []
            continue
        q = -0.5 * (b + np.copysign(np.sqrt(disc), b))
        low, high = sorted((q / c, a / q))
        allowed = [(low, high)] if c > 0 else [(-np.inf, low), (high, np.inf)]
        accepted = [
            (max(lo, x), min(hi, y))
            for lo, hi in accepted
            for x, y in allowed
            if max(lo, x) <= min(hi, y)
        ]
    return accepted


def test_every_history():
    panel = json.loads((wave.HERE / "wave.json").read_bytes())
    fresh = wave.HERE / "fresh"
    root = wave.HERE.parent / "rest" / "sample"
    keys = set(json.loads((fresh / "manifest.json").read_bytes())["cases"])
    assert len(keys) == 16 and keys | {one.KEY} == set(panel["cases"])
    z = norm.isf(0.01 / (17 * 21 * 2))
    np.testing.assert_allclose(z, panel["cutoff"])
    operators = pencil()
    empty = set()
    for key, saved in panel["cases"].items():
        _, _, f, _, _, y, _ = (
            receiver(fresh, key, FRESH) if key in keys else receiver(root, key, PIN)
        )
        drive = f[2:] - f[1:-1]
        polynomials = []
        for reference, row in zip(
            np.linspace(0, 0.1, 21), saved["contrasts"], strict=True
        ):
            np.testing.assert_allclose(reference, row["reference"])
            test = contrast(y, drive, operators, reference, z)
            for name, value in test.items():
                np.testing.assert_allclose(
                    value, row[name], rtol=1e-6, atol=1e-8, err_msg=key
                )
            polynomials.append(test["poly"])
        intervals = intersect(polynomials)
        listed = [(x, np.inf if y is None else y) for x, y in saved["intervals"]]
        np.testing.assert_allclose(intervals, listed, rtol=1e-6, atol=1e-8, err_msg=key)
        if not intervals:
            empty.add(key)
            assert not intersect(polynomials, 1e-10)
    assert one.KEY in empty and len(empty & keys) == 8


def test_manufactured_driven_solution():
    """Algebraic calibration only. These arrays are outside the observer evidence."""
    C, induction, rates, left, _ = pencil()
    rng = np.random.default_rng(4745)
    gain = 0.023
    field = rng.normal(size=120)
    reference = rng.normal(size=120)
    magnetic = rng.normal(size=42)
    impulses = rng.normal(size=(26, 120)) * 3
    readings = []
    for current in impulses:
        field = field + current + C @ magnetic
        magnetic = magnetic - gain * (induction @ field)
        readings.append(field + reference)
    y = np.array(readings)
    drive = np.diff(impulses[1:], axis=0)
    good = []
    wrong = []
    for g in wave.BANK:
        row = wave.polynomial(y, drive, left, rates, g)
        a, b = row["mean"]
        np.testing.assert_allclose(a + gain * b, 0, atol=1e-8)
        good.append(row)
        wrong.append(wave.polynomial(y, -drive, left, rates, g))

    def contains(rows):
        return any(
            a <= gain and (b is None or b >= gain) for a, b in wave.accepted(rows)
        )

    assert contains(good) and not contains(wrong)


def test_gap():
    from . import gap

    result = json.loads((wave.HERE / "gap.json").read_bytes())
    report = json.loads((wave.HERE / "wave.json").read_bytes())
    np.testing.assert_allclose(gap.RADIUS, result["radius"])
    c = result["radius"]
    np.testing.assert_allclose(np.exp(-(c**2) / 2) * 17 * 21, 0.01)
    assert set(result["cases"]) == set(report["cases"])
    for key, row in result["cases"].items():
        z = row["contrast_floor"] or c

        def restrictions(threshold):
            return [
                np.convolve(d["mean"], d["mean"])
                - threshold**2 * np.array(d["variance"])
                for d in report["cases"][key]["contrasts"]
            ]

        if row["distance"] > 0:
            assert not intersect(restrictions(z))
            assert z > c
        assert intersect(restrictions(z + 0.0011))
        np.testing.assert_allclose(row["distance"], np.sqrt(3) * (z - c))
        np.testing.assert_allclose(row["cost"], (z - c) ** 2 / 4)
