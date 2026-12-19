"""Round statistical chart, entropy balance and measurements of its input."""

import json

import numpy as np
from scipy.optimize import brentq

from .read import HERE, C, WORDS, conditional
from .ruler import BASIS

FEATURE = WORDS @ BASIS
MISMATCH = (WORDS < 0).sum(1)
ANGLE = 0.10


def chart(prob):
    """Use all four exterior answers, with the chosen contact integrated out."""
    z = FEATURE - prob @ FEATURE
    G = (z.T * prob) @ z
    rank = int(np.linalg.matrix_rank(G, tol=1e-10))
    if rank < 3:
        return dict(rank=rank)
    h = z @ np.linalg.inv(np.linalg.cholesky(G)).T
    np.testing.assert_allclose(h.T @ (prob[:, None] * h), np.eye(3), atol=1e-10, rtol=0)
    maxnorm = float(np.linalg.norm(h[prob > 0], axis=1).max())
    return dict(rank=rank, limit=float(np.arctan(1 / maxnorm)))


def geometry(q, chi):
    return (
        16 * np.pi * q * np.sin(chi) ** 2,
        16 * np.pi * q**1.5 * (chi - np.sin(chi) * np.cos(chi)),
    )


def fixed(q, chi0=ANGLE):
    V = geometry(0.5, chi0)[1]
    chi = brentq(lambda u: geometry(q, u)[1] - V, 0, np.pi / 2, xtol=1e-15)
    return geometry(q, chi)[0], chi


def phi(chi):
    return np.sin(chi) ** 2 - 1.5 * (chi - np.sin(chi) * np.cos(chi)) / np.tan(chi)


def price(c, chi=ANGLE):
    return np.log(2) / (c * np.pi * phi(chi))


def reader(c, g, p, r=None):
    """Fixed arm with context r, defaulting to the same contact imbalance."""
    ref = g if r is None else r
    p0 = 4**ref / (1 + 4**ref)
    a = np.array([1 - p, p]) @ conditional(g, c)
    b = np.array([1 - p0, p0]) @ conditional(ref, c)
    hits = (a * MISMATCH + b * (4 - MISMATCH)) / 8
    q = hits.sum()

    def d(gap, x):
        return 2 + gap * (2 * x - 1)

    np.testing.assert_allclose(
        q, 0.5 + c * (d(g, p) - d(ref, p0)) / 16, atol=1e-14, rtol=0
    )
    area, chi = fixed(q)
    stats = chart(hits / q)
    if stats["rank"] != 3 or chi >= stats["limit"]:
        raise ValueError("ball reaches chart edge")
    return dict(q=float(q), chi=float(chi), area=float(area), **stats)


def calculate(c):
    base = geometry(0.5, ANGLE)[0]
    eta = price(c)
    results = []
    for g in range(3):
        p0 = 4**g / (1 + 4**g)
        raw = reader(c, g, p0)
        ctrl = reader(c, g, p0, (g + 1) % 3)
        raw["wrong_reference_q"] = ctrl["q"]
        raw["wrong_reference_price"] = float(price(c, ctrl["chi"]))
        for j in (-1, 1):
            w = np.array([1 - p0, p0]) * (1 + C * j * np.array([-1, 1]))
            p = w[1] / w.sum()
            z = reader(c, g, p)
            kl = p * np.log(p / p0) + (1 - p) * np.log((1 - p) / (1 - p0))
            delta = -g * np.log(4) * (p - p0) - kl
            loss = -delta - eta * (z["area"] - base)
            if loss < kl - 1e-10:
                raise ValueError("tangent failure")
            raw[str(j)] = dict(p=float(p), loss=float(loss), kl=float(kl), **z)
        results.append(raw)
    return dict(
        price=float(eta),
        half_angle_price=float(price(c, ANGLE / 2)),
        predictions=results,
    )


def observations(row):
    # These are grant fractions and local ranks from the actual reports.
    # No measurement of angular distance is supplied by this calculation.
    hits = np.array(row["hits_by_word"])
    assert hits.sum() == 8 * sum(s["sum"] for s in row["groups"])
    groups = []
    for g in (1, 2):
        for sign in (0, 1):
            a = hits[g, sign]
            group = row["groups"][2 * g + sign]
            n = group["n"]
            if n:
                d = chart(a / a.sum()) if a.sum() else dict(rank=0)
                groups.append(
                    dict(
                        g=g,
                        plus=sign,
                        n=n,
                        q=float(a.sum() / (8 * n)),
                        target=group["mean"],
                        se=float(np.sqrt(group["variance"] / n)),
                        **d,
                    )
                )
    return groups


def grant_evidence(row, c):
    """A direct score of the matched fraction against undisclosed central settings."""
    total = 0.0
    for data in row["groups"]:
        g = data["g"]
        p = 4**g / (1 + 4**g)
        base = np.array([1 - p, p]) @ conditional(g, c)
        count = np.bincount(MISMATCH, weights=base, minlength=5)
        prob = count[:, None] * count[None, :]
        delta = (np.arange(5)[:, None] - np.arange(5)[None, :]) / 8
        var = np.sum(prob * delta**2)
        slope = (data["mean"] - 0.5) / var
        total += slope * (data["sum"] - 0.5 * data["n"]) - data["n"] * np.log(
            np.sum(prob * np.exp(slope * delta))
        )
    return float(total)


def run():
    stored = json.loads((HERE / "match.json").read_bytes())
    tables = {}
    for name, c in (("outside", C), ("contrast", 1.0)):
        tables[name] = calculate(c)
        tables[name]["rate_scores"] = {
            k: grant_evidence(r[name]["paired"], c)
            for k, r in (stored["panels"] | stored["cases"]).items()
        }
        tables[name]["readings"] = {
            k: observations(r[name]["paired"])
            for k, r in (stored["panels"] | stored["cases"]).items()
        }
    return tables


if __name__ == "__main__":
    result = run()
    (HERE / "ball.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
