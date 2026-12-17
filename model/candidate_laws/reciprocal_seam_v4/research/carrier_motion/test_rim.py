"""Check the intended metric, raw probabilities and ability to detect a moved label."""

from itertools import permutations, product

import numpy as np

from . import focus_source as src
from . import rim_geometry as geom
from . import rim_reading as read
from . import rim_source as source
from .registration import digest
from .test_focus_range import gate
from .test_motion import same, saved


def predictions_from_gates():
    program = saved("rim_program")
    launch = np.array(program["launches"])
    launch = (launch[:, 0] + 1j * launch[:, 1]) / program["scale"]
    launch /= np.linalg.norm(launch, axis=1)[:, None]
    through = np.stack(
        [gate(k, 11)[2] * (gate(1, k)[:, src.ROWS] @ a) for a in launch for k in (1, 6)]
    )
    amp = through.sum(axis=1)
    w = (through / amp[:, None]).real
    assert np.max(abs(w[:, [4, 6, 7, 8]])) < 1e-13
    g = abs(amp) ** 2
    d = src.matrix()
    x, centre, n = source.vertices()
    planned = np.stack([centre + r * n[i] for i in source.ORDER for r in (0.02, 0.04)])
    assert np.linalg.norm(w[:, src.ROWS] @ x - planned, axis=1).max() < 1e-10
    assert abs(np.diag(w @ d @ w.T)).max() < 1e-10
    return g, w, d


def test_rim_receipts():
    prep = saved("rim_program")
    rebuilt = source.make()
    # Linear solvers may round a launch component on either side of a half unit.
    assert abs(np.array(prep["launches"]) - np.array(rebuilt["launches"])).max() <= 1
    assert rebuilt["scale"] == prep["scale"]
    data = saved("rim_signs")
    assert data["program_sha256"] == digest(source.PLAN)
    assert prep["pilot_sha256"] == digest(src.PILOT)
    same(saved("rim_forecast"), read.make())
    mean, w, d = predictions_from_gates()
    n = data["attempts"]
    for l, scale in [("C", 1), ("D", 0.5)]:
        rows = [r for group in data["receivers"][l] for r in group]
        for j, row in enumerate(rows):
            for site, count in row.items():
                expected = (
                    1 if site == "*" else 1 - (w @ d)[j, read.r.NAMES.index(site)] / 8
                )
                assert abs((2 * count - n) / n - mean[j] * scale * expected) < geom.EPS
    hits = saved("rim_pairs")
    n = hits["attempts"]
    product_means = (1 - w @ d @ w.T / 8) * np.outer(mean, mean) / 10
    for (i, j), count in zip(read.PAIRS, hits["products"], strict=True):
        assert abs((2 * count - n) / n - product_means[i, j]) < geom.PRODUCT
    result = geom.make()
    same(result, saved("rim_report"))
    assert result["max_self"] < 0.0000021 and result["max_frame_error"] < 0.0000013
    for z in result["geometry"].values():
        assert z["max_radius_error"] < 7e-7
        assert z["max_doubling_error"] < 2e-6
        assert z["max_pair_residual"] < 3.2e-6
        assert z["lower"][0] < 8 < z["upper"][0] and z["lower"][1] < 4 < z["upper"][1]


def test_all_false_matches_and_moments():
    table = geom.verify_pairs(saved("rim_pairs"), saved("rim_forecast")["surveys"])
    centre, match, first, second = geom.matching(table)
    assert (
        (centre, match) == (2, [0, 1, 2, 3]) and first < 0.000402 and second > 0.00253
    )
    idx = [1, 3, 7, 9]
    for perm in permutations(range(4)):
        change = np.arange(10)
        change[idx] = np.array(idx)[list(perm)]
        _, fit, _, _ = geom.matching(table[np.ix_(change, change)])
        assert fit == list(np.argsort(perm))
    _, _, directions = source.vertices()
    u = directions[1:]
    assert np.max(abs(u.mean(axis=0))) < 1e-14
    assert np.max(abs(u.T @ u - 4 * np.eye(3) / 3)) < 1e-14
    assert np.min(np.prod(u, axis=1)) > 0.19
    full = np.vstack((u, -u))
    for i, j, k in product(range(3), repeat=3):
        assert abs((full[:, i] * full[:, j] * full[:, k]).mean()) < 1e-14
    # Applying the four sign triples in oblique coefficients spoils the radius.
    assert np.ptp(np.linalg.norm(u @ np.linalg.cholesky(read.r.GRAM), axis=1)) > 0.7
