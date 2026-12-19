"""Receiver 79. Alternate quotient coordinates and a bound on a whole gain interval."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.stats import chi2

from . import ball, induction
from .test_growth import oriented, transfers
from .test_sources import delivered, ROOT, PIN, REST_PIN

HERE = Path(__file__).parent
ALPHA = 0.01 / 17
GAIN = 0.01
EARLIER = "shuttle/L1-910326/quiet"


def geometry_and_reports(info, tape):
    M, N, C, _, volume = ball.fan(info)
    _, degree, oriented_edges, flip, _, low, high = oriented(info)
    B = oriented_edges * (2 * flip / degree)
    w = -(C * B).sum(0) / degree
    np.testing.assert_allclose(-C * w, B, atol=1.0e-12)
    flow, _, _, odd = transfers(info, tape, low, high)
    moved = (flow != 0) & (odd != 0)
    raw = ball.chart(info["faces"]).xyz[info["faces"]]
    chord = np.linalg.norm((raw[high] - raw[low]).sum(1), axis=1) / 3
    # The source-free frequency is the largest singular value of curl
    # between the two energy norms. Check via their Cholesky factors.
    whitened = np.linalg.cholesky(N).T @ C
    curl = np.linalg.solve(np.linalg.cholesky(M), whitened.T).T
    rate = svdvals(curl)[0]
    assert np.isclose(chord[moved.any(0)].max(), 1 / 3, rtol=0, atol=1.0e-13)
    assert 2 / rate < min(chord)
    trial = induction.TRIAL
    g = dict(
        volume=volume,
        lowest_electric=svdvals(N)[-1],
        highest_mode=rate**2,
        stability_limit=2 / rate,
        trial=(
            np.linalg.norm(whitened @ trial)
            / np.linalg.norm(np.linalg.cholesky(M).T @ trial)
        )
        ** 2,
        shortest_chord=chord.min(),
        longest_moved=chord[moved.any(0)].max(),
        moved=int(moved.sum()),
    )
    # Keep the unused final slot as a sentinel. Using a terminal
    # or intermediate close in place of the opening should fail.
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    y = np.vstack([y, np.full(120, np.nan)])
    return g, (M, N, C, w, z, y)


def independent(M, N, C, w, z, y):
    """Adjacent contrasts suffice in time and space. Whiten both covariance pencils."""
    T = len(z)
    H = np.diff(np.eye(T - 1), axis=0)
    R = np.diff(np.eye(42), axis=0)
    L = np.diff(np.eye(T), axis=0)
    magnetic = H @ L @ (z * w) @ R.T
    mapping = np.linalg.solve(M, R.T).T @ C.T @ N
    electric = H @ y[: T - 1] @ mapping.T
    # Time and space operators for the reported-difference and
    # measured-opening noises. No diagonal approximations.
    temporal, U = eigh((H @ L) @ (H @ L).T, H @ H.T)
    spatial, V = eigh(3 * mapping @ mapping.T, (39 / 25) * (R * w) @ (R * w).T)
    assert min(temporal) > 0 and min(spatial) > 0
    return U.T @ magnetic @ V, U.T @ electric @ V, temporal[:, None], spatial[None, :]


def score(parts, g):
    a, b, r, s = parts
    if np.isinf(g):
        return (b**2 / s).sum()
    return ((a + g * b) ** 2 / (r + s * g * g)).sum()


def reject_through(parts, end, threshold):
    """Lower bound on [0,end]. Interchange terms to use the reciprocal gain."""
    a, b, r, s = parts
    pending = [(0.0, end)]
    while pending:
        lo, hi = pending.pop()
        # Complete the square for each term. For n=a+gb and d=r+s g²,
        # n²/d >= 2pn - p²d for any fixed p. Choose the tight p at the
        # midpoint. The sum on the right is concave over the entire gap.
        mid = (lo + hi) / 2
        half = (hi - lo) / 2
        p = (a + mid * b) / (r + s * mid * mid)
        center = (p * (a + mid * b)).sum()
        slope = 2 * (p * (b - mid * s * p)).sum()
        least = center - half * abs(slope) - half**2 * (s * p * p).sum()
        if least > threshold + 1.0e-7:
            continue
        assert hi - lo > 1.0e-10 and center > threshold, (lo, hi, least, threshold)
        pending.extend([(lo, mid), (mid, hi)])


def deliveries():
    for folder, pin in ((ROOT, PIN), (HERE.parent / "rest" / "sample", REST_PIN)):
        raw = (folder / "manifest.json").read_bytes()
        assert sha256(raw).hexdigest() == pin
        for key, spec in json.loads(raw)["cases"].items():
            if folder == ROOT or key == EARLIER:
                yield key, delivered(key, spec, folder)


def certify_all(parts, cutoff):
    a, b, r, s = parts
    reject_through(parts, GAIN, cutoff)
    reject_through((b, a, s, r), 1 / GAIN, cutoff)


def test_individual():
    from scipy.optimize import minimize_scalar

    report = json.loads((HERE / "induction.json").read_bytes())
    assert report["alpha"] == ALPHA
    fresh = []
    minimum = 0.0
    compatible = []
    names = set()
    for key, (info, tape) in deliveries():
        names.add(key)
        row = report["cases"][key]
        geometry, data = geometry_and_reports(info, tape)
        for name, x in geometry.items():
            np.testing.assert_allclose(row["geometry"][name], x, rtol=1.0e-10)
        parts = independent(*data)
        saved = row["faraday"]
        df = 41 * (info["passes"] - 2)
        limit = chi2.isf(ALPHA, df)
        assert saved["df"] == df
        np.testing.assert_allclose(saved["threshold"], limit, atol=1.0e-8, rtol=0)
        for trial, g in (("zero", 0.0), ("large", np.inf)):
            value = score(parts, g)
            np.testing.assert_allclose(saved[trial]["chi2"], value, rtol=1.0e-10)
            np.testing.assert_allclose(
                saved[trial]["upper"], chi2.sf(value, df), rtol=1.0e-8, atol=1.0e-200
            )
        # Check the implementation at the fixed gain under a different
        # time basis, quotient map and spatial noise normalization.
        native = induction.coordinates(*data)
        np.testing.assert_allclose(
            score(native, GAIN), score(parts, GAIN), rtol=1.0e-10
        )
        assert score(parts, GAIN) < limit
        lo, hi = saved["outer_gain"]
        assert 0 < lo < GAIN
        reject_through(parts, lo, limit)
        if hi is None:
            assert score(parts, 1 / 9) < limit and score(parts, np.inf) < limit
            compatible.append(key)
        else:
            assert GAIN < hi < 1 / 9
            a, b, r, s = parts
            reject_through((b, a, s, r), 1 / hi, limit)
        if key != EARLIER:
            # A local numerical minimum only suggests a candidate floor.
            # Both entire half-lines must pass the separate inequality.
            trial = minimize_scalar(
                lambda g: score(parts, g),
                bounds=(0.0, 0.08),
                method="bounded",
                options={"xatol": 1.0e-9},
            )
            lower = np.floor(trial.fun)
            certify_all(parts, lower)
            minimum += lower
            fresh.append([x.ravel() for x in np.broadcast_arrays(*parts)])
    assert names == set(report["cases"]) and len(names) == 17
    assert compatible == ["shuttle/L1-990040/quiet"]

    # Exploratory external check. A single receiver never pools starts.
    # Independent histories give additive chi-square statistics for every
    # fixed gain tuple. A lower bound holding for all tuples can be used
    # without treating the minimizer as a parameter chosen in advance.
    joined = tuple(np.concatenate(v) for v in zip(*fresh, strict=True))
    df = joined[0].size
    assert len(fresh) == 16 and df == 30750
    np.testing.assert_allclose(
        score(joined, GAIN), 32159.412745278, atol=1.0e-5, rtol=0
    )
    assert minimum >= 31957 and chi2.sf(minimum, df) < 7.642e-7
    certify_all(joined, 32016)
    assert chi2.sf(32016, df) < 2.337e-7


def test_unit_drive():
    """Numerical consistency controls only. No repair evidence in this fixture."""
    _, (info, tape) = next(deliveries())
    _, (M, N, C, w, _, _) = geometry_and_reports(info, tape)
    T = 16
    h = np.zeros((T + 1, 42))
    y = np.zeros((T, 120))
    source = np.zeros_like(y)
    source[2, 67] = 1.0
    curl = np.linalg.solve(M, C.T @ N)
    for t in range(T):
        y[t] = (y[t - 1] if t else 0) + source[t] + C @ h[t]
        h[t + 1] = h[t] - GAIN * curl @ y[t]
    assert np.linalg.norm(h) > 0
    z = h[:-1] / w
    # Add an arbitrary static electric reference and a label-dependent
    # common spoke. Both should vanish in the residual.
    inputs = (M, N, C, w, z + np.arange(T)[:, None] / w, y + np.linspace(-2, 1, 120))
    for method in (independent, induction.coordinates):
        parts = method(*inputs)
        assert score(parts, GAIN) < 1.0e-18
    hull = induction.bounds(*induction.coordinates(*inputs))["outer_gain"]
    assert hull[0] <= GAIN and (hull[1] is None or GAIN <= hull[1])
    # The same trial with a corrupted single magnetic report must fail
    # at the tested gain using its calibrated noise, even after projection.
    inputs[4][7, 15] += 256.0
    bad = independent(*inputs)
    check = induction.coordinates(*inputs)
    np.testing.assert_allclose(score(bad, GAIN), score(check, GAIN), rtol=1.0e-10)
    assert score(bad, GAIN) > chi2.isf(ALPHA, (T - 2) * 41)
