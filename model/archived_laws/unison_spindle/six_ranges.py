"""Fit fourteen reciprocal comparisons, then score both held receivers."""

from itertools import combinations
import json

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
from scipy.stats import chi2, norm

from .six_stations import HERE, HOMES, OTHER

PAIRS = tuple(combinations(range(6), 2))[:-1]
LEFT, RIGHT = np.array(PAIRS).T
MATCH = np.eye(14)[[PAIRS.index(tuple(sorted(e))) for e in OTHER]]


def fit_linear(X, y, cov):
    C = np.linalg.solve(cov, X)
    V = np.linalg.inv(X.T @ C)
    b = V @ (C.T @ y)
    r = y - X @ b
    return b, V, float(r @ np.linalg.solve(cov, r))


def scale(arc, chart):
    return arc if chart == "arc" else 2 * np.sin(arc / 2)


def calibrate(train, kind, chart):
    y = np.concatenate([r[kind]["y"] for r in train])
    cov = block_diag(*[r[kind]["covariance"] for r in train])
    d = np.concatenate(
        [scale(np.asarray(r["angles"])[tuple(np.array(OTHER).T)], chart) for r in train]
    )
    b, V, loss = fit_linear(np.column_stack([np.ones_like(d), -d]), y, cov)
    avg, _, flat = fit_linear(np.ones((len(d), 1)), y, cov)
    return dict(
        offset=b[0],
        slope=b[1],
        se=np.sqrt(V[1, 1]),
        cov=V.tolist(),
        chi2=loss,
        dof=len(y) - 2,
        upper=chi2.sf(loss, len(y) - 2),
        constant=avg[0],
        flat_chi2=flat,
        resolved=bool(b[1] > 1.96 * np.sqrt(V[1, 1])),
    )


def matrix(values):
    M = np.zeros((6, 6))
    M[LEFT, RIGHT] = M[RIGHT, LEFT] = values
    M[4, 5] = M[5, 4] = np.nan
    return M


def gram(square):
    return (square[0, 1:, None] + square[None, 0, 1:] - square[1:, 1:]) / 2


def diagnosis(b, V, cal):
    # Work in units of the unscaled area deficit. No division by a weak slope.
    deficits = cal["offset"] - b
    radius = norm.isf(0.025 / 6) * np.sqrt(np.diag(V) + cal["cov"][0][0])

    def anchors(v):
        return matrix(v)[:4, :4]

    M = gram(anchors(deficits**2))
    error = gram_error(anchors(2 * abs(deficits) * radius + radius**2))
    w = np.linalg.eigvalsh(M)
    bound = np.linalg.norm(error, 2)
    positive = bool(np.min((anchors(deficits - radius))[np.triu_indices(4, 1)]) > 0)
    return dict(
        anchor_eigenvalues=w.tolist(),
        error_bound=bound,
        anchor_positive=positive,
        certified=bool(cal["resolved"] and positive and w[0] > bound),
        negative_ranges=int((deficits < 0).sum()),
    )


def gram_error(err):
    M = (err[0, 1:, None] + err[None, 0, 1:] + err[1:, 1:]) / 2
    np.fill_diagonal(M, err[0, 1:])
    return M


def embed(b, V, cal, dim):
    # This routine sees no bearings, withheld distances, graph labels or held detector values.
    L = np.linalg.inv(np.linalg.cholesky(V))
    slope = cal["slope"]

    def residual(v):
        coords = v.reshape(6, dim)
        d = np.linalg.norm(coords[LEFT] - coords[RIGHT], axis=1)
        return L @ (cal["offset"] - slope * d - b)

    rng = np.random.default_rng(20261219)
    solutions = [least_squares(residual, rng.normal(size=6 * dim), max_nfev=500) for _ in range(12)]
    best = min(solutions, key=lambda r: r.cost)
    x = best.x.reshape(6, dim)
    d = cdist(x, x)
    return dict(
        length=d[4, 5],
        loss=2 * best.cost,
        origin0=(x - x[4]).tolist(),
        origin319=(x - x[5]).tolist(),
        converged=bool(best.success),
    )


def predict(panel, cal, surface):
    y, cov = np.array(panel["y"]), np.array(panel["covariance"])
    b, V, lack = fit_linear(MATCH, y, cov)
    a = cal["out"]
    plane, space = [embed(b, V, a, dim) for dim in (2, 3)]
    lengths = dict(surface=surface, plane=plane["length"], space=space["length"])
    forecast = {
        kind: dict(
            constant=s["constant"],
            **{key: s["offset"] - s["slope"] * v for key, v in lengths.items()},
        )
        for kind, s in cal.items()
    }
    return dict(
        symmetric=b.tolist(),
        se=np.sqrt(np.diag(V)).tolist(),
        reciprocity_chi2=lack,
        reciprocity_upper=chi2.sf(lack, 14),
        anchor=diagnosis(b, V, a),
        plane=plane,
        space=space,
        lengths=lengths,
        forecast=forecast,
    )


def score(frozen, answers, kind):
    y = np.array([r[kind]["y"] for r in answers])
    var = np.array([np.diag(r[kind]["covariance"]) for r in answers])
    pred = {
        name: np.array([f["forecast"][kind][name] for f in frozen])[:, None]
        for name in ("constant", "surface", "plane", "space")
    }
    out = {}
    for name, v in pred.items():
        d = v - pred["space"]
        obs = (y - v) ** 2 / var
        diff = obs - (y - pred["space"]) ** 2 / var
        out[name] = dict(
            chi2=obs.sum(),
            by_sender=obs.sum(0).tolist(),
            extra=diff.sum(),
            se=2 * np.sqrt((d * d / var).sum()),
            separation=np.sqrt((d * d / var).sum()),
        )
    return dict(readings=y.tolist(), se=np.sqrt(var[0]).tolist(), dof=y.size, scores=out)


def paths(rows, k):
    parts = [r for h in rows for key, r in h["path"].items() if key.endswith("-" + str(k))]
    ans = {}
    for name in ("outward", "through_partner", "late", "early"):
        info, dot, cross = [sum(r[name][j] for r in parts) for j in ("info", "dot", "transverse")]
        ans[name] = dict(
            n=len(parts),
            gain=dot - info / 2,
            expected=info / 2,
            coefficient=dot / info,
            ideal_accuracy=norm.cdf(np.sqrt(info) / 2),
            se=1 / np.sqrt(info),
            z=dot / np.sqrt(info),
            transverse=cross / np.sqrt(info),
        )
    return ans


def report(data):
    records = data["records"]
    train = [r for r in records.values() if r["group"] == "fit" and "out" in r]
    check = {k: r for k, r in records.items() if r["group"] == "check" and "out" in r}
    out = dict(checks=list(check), pairs=PAIRS, homes=HOMES)
    for chart in ("arc", "chord"):
        cal = {k: calibrate(train, k, chart) for k in ("out", "return")}
        # Keep the comparison from bearings separate from both fitted coordinate models.
        frozen = {
            k: predict(r["out"], cal, scale(r["angles"][4][5], chart)) for k, r in check.items()
        }
        scores = {
            k: score(list(frozen.values()), [r["held"] for r in check.values()], k)
            for k in ("out", "return")
        }
        out[chart] = dict(calibration=cal, by_sphere=frozen, held=scores)
    out["intervention"] = {str(k): paths(check.values(), k) for k in (26, 32)}
    return out


if __name__ == "__main__":
    data = json.loads((HERE / "six_stations.json").read_bytes())
    (HERE / "six_ranges.json").write_text(json.dumps(report(data), indent=2, allow_nan=False) + "\n")
