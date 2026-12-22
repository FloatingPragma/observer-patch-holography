"""Independent angular meter audit using the actual 1279 deliveries.

Supply all five L3 survey roots in study order. Use real spherical harmonics,
a singular value decomposition for each time design and a generalized
eigenproblem in the detector coordinates. No link forecast is involved.
"""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import gammainc, gammaincc

from ...unison_loom import moment_map
from ..transit import surveys
from . import audit

HERE = Path(__file__).parent
DESIGNS = ("all1", "all2", "pair1", "pair2", "plus", "minus")


def endpoints(faces):
    # The meter columns follow sorted pairs of corners. Read each side
    # only once, positively at its lower-numbered home.
    owners = {}
    for i, (u, v, w) in enumerate(faces):
        for edge in ((u, v), (v, w), (w, u)):
            owners.setdefault(tuple(sorted(edge)), []).append(i)
    a, b = np.array([owners[k] for k in sorted(owners)]).T
    assert np.all(a < b) and len(a) == 1920
    assert np.all(np.bincount(np.r_[a, b]) == 3)
    return a, b


def read(tape, ends, basis):
    a, b = ends
    d = basis[a] - basis[b]
    # Opening label j+1 measures the signal after close j.
    y = (tape["lo"][1:] @ d + tape["hi"][1:] @ d) / 2
    # Also compute the covariance as a sum of home contributions, including
    # the negative correlation from opposite uses of each edge.
    covariance = 3 * (d.T @ d)
    cross = basis[a].T @ basis[b]
    check = 3 * (3 * basis.T @ basis - cross - cross.T)
    np.testing.assert_allclose(covariance, check, rtol=1e-11, atol=2e-10)
    return y, covariance


def estimate(meter, covariance, own, other=None):
    n, p = own.shape
    nuisance = np.ones((n, 1))
    if other is not None:
        nuisance = np.column_stack((nuisance, other))
    x = own - nuisance @ np.linalg.lstsq(nuisance, own, rcond=None)[0]
    left, sv, _ = np.linalg.svd(x, full_matrices=False)
    if sv[-1] <= sv[0] * 1e-10:
        raise ValueError("deficient design")
    np.testing.assert_allclose(left.T @ nuisance, 0, atol=1.0e-8)
    pred = left.T @ own
    measured = left.T @ meter
    assert pred.shape == measured.shape == (p, p)
    squared = eigvalsh(measured.T @ measured, covariance)[::-1]

    def product(a, b):
        return float(np.trace(np.linalg.solve(covariance, a.T @ b)))

    power = product(measured - pred, measured - pred)
    norm = product(pred, pred)
    return dict(
        count=n,
        singular=squared.tolist(),
        power=power,
        gain=product(measured, pred) / norm,
        se=1 / sqrt(norm),
    )


def history(root):
    info, tape, digest = surveys.open_survey(root, 1279)
    parent, q = audit.reconstruct(info, tape)
    # The last close has no following opening and no surviving discrepancy.
    q = q[:-1]
    assert np.all(q.sum(axis=1) == 0)
    final = np.flatnonzero(np.count_nonzero(q, axis=1) == 2)
    np.testing.assert_array_equal(final, np.arange(final[0], len(q)))
    plus = q[final].argmax(1)
    minus = q[final].argmin(1)
    for path in (plus, minus):
        np.testing.assert_array_equal(parent[final[1:], path[1:]], path[:-1])
    ends = endpoints(info["faces"])
    U = moment_map.bearings(info)
    quad = moment_map.basis(U, 2) / sqrt(5)
    out = dict(manifest=digest)
    for degree, points in enumerate((U, quad), 1):
        np.testing.assert_allclose(np.sum(points**2, axis=1), 1, atol=1e-13, rtol=0)
        Y, cov = read(tape, ends, points)
        design = q @ points
        pair = points[plus] - points[minus]
        np.testing.assert_allclose(design[final], pair, atol=1e-13, rtol=0)
        out[f"all{degree}"] = estimate(Y, cov, design)
        out[f"pair{degree}"] = estimate(Y[final], cov, pair)
        if degree == 1:
            out["plus"] = estimate(Y[final], cov, U[plus], -U[minus])
            out["minus"] = estimate(Y[final], cov, -U[minus], U[plus])
    return out


def run(*roots):
    rows = {}
    for seed, root in zip(audit.SEEDS, roots, strict=True):
        rows[seed] = history(root)
        print(seed, "checked at 1279", file=sys.stderr, flush=True)
    return dict(
        plan=sha256((HERE / "MOMENT_PLAN.md").read_bytes()).hexdigest(), histories=rows
    )


def verify(report):
    expected = json.loads((HERE / "moment.json").read_bytes())
    base = (HERE / "survey.json").read_bytes()
    assert expected["survey"] == sha256(base).hexdigest()
    assert (
        report["plan"]
        == expected["plan"]
        == sha256((HERE / "MOMENT_PLAN.md").read_bytes()).hexdigest()
    )
    alpha = 0.01 / (5 * 6 * 3)
    assert expected["alpha"] == alpha
    assert set(expected["histories"]) == set(report["histories"]) == set(audit.SEEDS)
    for seed, row in report["histories"].items():
        copy = expected["histories"][seed]
        station = json.loads(base)["histories"][seed]
        assert station["manifest"] == copy["manifest"] == row["manifest"]
        first = row["all1"]["count"] - row["pair1"]["count"] + 1
        assert first == copy["first_pair"]
        assert copy["returns"] == sum(
            r["start"] >= first for r in station["excursions"]
        )
        errors = []
        for key in DESIGNS:
            for field in ("count", "singular", "power", "gain", "se"):
                x, y = row[key][field], copy[key][field]
                np.testing.assert_allclose(x, y, rtol=0, atol=1e-8)
                errors.extend(np.atleast_1d(abs(np.asarray(x) - y)))
            values = row[key]
            d = len(values["singular"])
            rank = gammaincc(d / 2, min(values["singular"]) / 2)
            tails = [fn(d * d / 2, values["power"] / 2) for fn in (gammainc, gammaincc)]
            resid = min(1.0, 2 * min(tails))
            offset = values["se"] * NormalDist().inv_cdf(alpha / 2)
            interval = [values["gain"] + offset, values["gain"] - offset]
            for actual, field in (
                (rank, "rank_tail"),
                (resid, "residual_tail"),
                (interval, "interval"),
            ):
                saved = copy[key][field]
                np.testing.assert_allclose(actual, saved, rtol=0, atol=1e-9)
                errors.extend(np.atleast_1d(abs(np.asarray(actual) - saved)))
                if field == "interval":
                    for gain in (0, 1):
                        assert (saved[0] <= gain <= saved[1]) == (
                            actual[0] <= gain <= actual[1]
                        )
                else:
                    assert (actual < alpha) == (saved < alpha)
        print(seed, "maximum absolute discrepancy", max(errors))


if __name__ == "__main__":
    verify(run(*map(Path, sys.argv[1:])))
