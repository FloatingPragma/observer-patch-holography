"""The release forecast has no access to closing meters or appointment lists."""

import json
import numpy as np
from scipy.special import ndtr, logsumexp
from . import packet


def rank_prob(mean, covariance, degree=80):
    """Integrate rank probabilities by the correlation integral of a Gaussian pair."""
    idx = np.arange(3)
    j, k = (idx + 1) % 3, (idx + 2) % 3
    cov = covariance
    d = cov[:, idx, idx]

    def diff(a):
        sd = np.sqrt(d + d[:, a] - 2 * cov[:, idx, a])
        return sd, (mean - mean[:, a]) / sd

    sj, u = diff(j)
    sk, v = diff(k)
    rho = (d - cov[:, idx, j] - cov[:, idx, k] + cov[:, j, k]) / (sj * sk)
    if np.max(np.abs(rho)) > 0.75:
        raise ValueError("quadrature domain")
    a, b = ndtr(u), ndtr(v)
    upper = a * b
    nodes, weights = np.polynomial.legendre.leggauss(degree)
    minus, plus = (u - v) ** 2 / 4, (u + v) ** 2 / 4
    for node, w in zip(nodes, weights, strict=True):
        z = rho * (node + 1) / 2
        upper += (
            w
            * rho
            / (4 * np.pi)
            * np.exp(-minus / (1 - z) - plus / (1 + z))
            / np.sqrt(1 - z * z)
        )
    lower = upper + 1 - a - b
    out = (2 + 2 * upper - lower) / 8
    np.testing.assert_allclose(out.sum(1), 7 / 8, atol=1e-12, rtol=0)
    return out


def direction(x):
    order = np.argsort(-x, axis=1, kind="stable")
    return np.eye(3)[order[:, 0]] - np.eye(3)[order[:, 2]]


def forecast(rows, opening, kick, gain):
    _, home, q = rows.T
    q = q[:, None]
    m = packet.chart()[-1][home]
    d = 1.5 * np.eye(3) - 1.25 * 39 / 25 * (m @ m.transpose(0, 2, 1))
    if np.linalg.eigvalsh(d).min() < 0.65:
        raise ValueError("negative smoothing budget")
    o = (opening[:, 1] + opening[:, 2]) / 2
    f = kick[:, 1] / 2 + kick[:, 2]
    g = gain[:, 1] / 2 + gain[:, 2]
    x = o + g + f
    p = rank_prob(q * x, d)
    opp = rank_prob(-q * x, d)
    rival = dict(
        native=p,
        even=(p + opp) / 2,
        reversed=opp,
        no_gain=rank_prob(q * (o + f), d),
        no_loop=rank_prob(q * (o + g), np.broadcast_to(1.5 * np.eye(3), d.shape)),
    )
    prior = opening[:, 0] + kick[:, 0] + gain.sum(1)
    return direction(q * x), direction(x), direction(q * prior), direction(prior), rival


def answer(rows, labels, outcome):
    _, h, q = rows.T
    peers = packet.chart()[2][h]
    np.testing.assert_array_equal(np.sort(labels), np.sort(peers))
    initial, peer, final, other = (outcome.astype(int) // k % 3 for k in (27, 9, 3, 1))
    np.testing.assert_array_equal(initial + peer, final + other)
    moved = initial != final
    first = np.where(moved.any(1), moved.argmax(1), 3)
    check = np.arange(3) <= first[:, None]
    if np.any(check & ((initial != q[:, None] + 1) | (peer != 1))):
        raise ValueError("isolation failed")
    hit = np.arange(3) == first[:, None]
    if np.any(hit & ((final != 1) | (other != 1 + q[:, None]))):
        raise ValueError("not a transfer")
    return (
        ((labels[:, :, None] == peers[:, None, :]) & hit[:, :, None])
        .any(1)
        .astype(float)
    )


def log_e(scores, both=False):
    bets = np.array([0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8])
    if both:
        bets = np.r_[bets, -bets]
    return float(logsumexp(np.log1p(bets[:, None] * scores).sum(1)) - np.log(len(bets)))


def summarize(rows, direct, unsigned, y, highlow, neutral, models):
    def dot(a, b):
        return np.sum(a * b, axis=1)

    def align(mask, feature=direct):
        z = dot(feature[mask], y[mask])
        return dict(n=len(z), high=int(sum(z > 0)), low=int(sum(z < 0)), log_e=log_e(z))

    def moment(a, p):
        f = dot(a, p)
        z = dot(a, y)
        return dict(
            predicted=float(f.sum()),
            observed=int(z.sum()),
            log_e=log_e((z - f) / 2, True),
        )

    return dict(
        n=len(rows),
        miss=int(sum(y.sum(1) == 0)),
        signed=align(slice(None)),
        unsigned=align(slice(None), unsigned),
        double=align(rows[:, 2] == 1),
        vacancy=align(rows[:, 2] == -1),
        home0=align(rows[:, 1] == 0),
        contrast={k: moment(highlow, p) for k, p in models.items()},
        unsigned_residual=moment(neutral, models["native"]),
    )


def report():
    by = {}
    pooled = []
    for key, data in packet.load():
        rows = data["rows"]
        direct, unsigned, lagged, neutral, models = forecast(
            rows, data["opening"], data["kick"], data["gain"]
        )
        y = answer(rows, data["labels"], data["outcome"])
        record = (rows, direct, unsigned, y, lagged, neutral, models)
        pooled.append(record)
        by[key] = summarize(*record)
    arrays = [np.concatenate(a) for a in zip(*(p[:-1] for p in pooled), strict=True)]
    fits = {k: np.concatenate([p[-1][k] for p in pooled]) for k in pooled[0][-1]}
    return dict(
        plan=packet.PLAN,
        receipt=packet.digest(packet.HERE / "view" / "hashes.json"),
        all=summarize(*arrays, fits),
        cases=by,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
