"""Paired signal measurements. No eigenspectrum or fitted propagation law."""

import json
import numpy as np
from . import pulse, paired_acquire
from ..chime import ticks, memory

ROOT = paired_acquire.ROOT
# Locations are pairs of local site IDs, equivalent s on a synchronous cut.
PAIRS = np.array(
    [
        [0, 0],
        [1, 1],
        [2, 2],
        [2, 3],
        [4, 4],
        [3, 3],
        [3, 2],
        [5, 5],
        [6, 6],
        [0, 2],
        [0, 3],
        [2, 0],
        [3, 0],
        [1, 5],
        [5, 1],
        [4, 6],
        [6, 4],
    ]
)


def verify_pairs():
    # Axial coordinates (i,j) have longitudinal coordinate i+j/2.
    twice_x = [2 * i + j for i, j in paired_acquire.SITES]
    legal = {
        (a, b) for a, x in enumerate(twice_x) for b, y in enumerate(twice_x) if x == y
    }
    if len(PAIRS) != len(legal) or set(map(tuple, PAIRS)) != legal:
        raise ValueError("mismatched joint receipt")
    return True


def response(log, data, smooth=4):
    verify_pairs()
    sites = data["sites"]
    words = data["signs"].astype(float)
    if str(data["home_sha"]) != log["records_sha256"]:
        raise ValueError("wrong opening")
    ticks.verify(
        data,
        memory.settings(log["level"])[1],
        len(data["position"]) - 1,
        len(log["faces"]),
    )
    if not np.array_equal(
        words.T @ words, len(words) * np.eye(words.shape[1])
    ) or np.any(words.sum(0)):
        raise ValueError("uncalibrated launch")
    y = data["position"].astype(float)
    y -= y[0:1].copy()
    # Direct measured response from a sum of independent detector records.
    K = pulse.matrix(log)
    w = np.zeros((K.shape[0], sites.size))
    w[sites.ravel(), np.arange(sites.size)] = 1.0
    for _ in range(smooth):
        w -= K @ w / 8
    w += smooth * K @ w / 8
    raw = words.T @ (y @ w) / (len(words) * float(data["amplitude"]))
    k = sites.shape[1]
    return np.stack([raw[:, :k, :k], raw[:, k:, k:]], axis=1), raw[:, :k, k:], w


def noiseless(log, sites, sm=4):
    K = pulse.matrix(log)
    w = np.zeros((K.shape[0], sites.size))
    w[sites.ravel(), np.arange(sites.size)] = 1
    for _ in range(sm):
        w -= K @ w / 8
    w += sm * (K @ w) / 8
    r = np.stack([pulse.analytic(log, s, 40) @ w for s in sites.ravel()], axis=1)
    k = sites.shape[1]
    return np.stack([r[:, :k, :k], r[:, k:, k:]], axis=1)


def intervals(g):
    stationary = np.diagonal(g, axis1=-2, axis2=-1)
    return stationary[..., None, :] * stationary[..., None] / (g * g.swapaxes(-1, -2))


def pair(d, pairs=PAIRS):
    return (
        d[..., 0, pairs[:, 0, None], pairs[:, 0]]
        + d[..., 1, pairs[:, 1, None], pairs[:, 1]]
    ) / 2


def gram(d):
    return (d[0, :, None] + d[0, None, :] - d) / 2


def ranges(g, lo=18, hi=28, sigma=3.0, pairs=PAIRS):
    from scipy.ndimage import gaussian_filter1d

    y = gaussian_filter1d(g, sigma, axis=0) if sigma else g
    t = np.arange(lo, hi + 1)
    d = (1 - intervals(y[t])) * t[:, None, None, None] ** 2
    return pair(d.mean(0), pairs), d


def self_curve(g):
    yy = g.diagonal(axis1=-2, axis2=-1)
    t = np.arange(16, 33)
    panel = yy[t].reshape(len(t), -1)
    y = panel.mean(1)
    v = np.stack([np.ones(len(t)), -np.log(t)], axis=1)
    c, p = np.linalg.lstsq(v, np.log(y), rcond=None)[0]
    errors = {}
    for name, slope in [("constant", 0.0), ("inverse", 1.0), ("learned", p)]:
        template = t ** (-slope)
        pred = template * (template @ y) / (template @ template)
        errors[name] = float(np.linalg.norm(y - pred) / np.linalg.norm(y))
    return dict(
        count=t.tolist(),
        response=y.tolist(),
        power=p,
        intercept=c,
        individual_power=np.linalg.lstsq(v, np.log(panel), rcond=None)[0][1].tolist(),
        errors=errors,
    )


def embed(d):
    H = np.eye(len(d)) - 1 / len(d)
    values, V = np.linalg.eigh(-0.5 * H @ d @ H)
    return values[::-1], V[:, ::-1] * np.sqrt(values[::-1].clip(min=0))


def distances(points):
    return ((points[:, None, :] - points[None, :, :]) ** 2).sum(-1)


def compare_model(d, e):
    vals, fit = embed(d)
    mask = np.triu_indices(len(e), k=1)

    def relative(a, b):
        return float(np.linalg.norm(a - b) / np.linalg.norm(b))

    data = dict(
        principal=vals[:6].tolist(),
        squared_ranges=d.tolist(),
        tetrahedron_gram=gram(d)[1:4, 1:4].tolist(),
        first_three=fit[:, :3].tolist(),
    )
    for dim in (2, 3, 4):
        pred = distances(fit[:, :dim])
        data[str(dim)] = dict(
            squared_error=relative(pred[mask], e[mask]),
            error=relative(np.sqrt(pred[mask]), np.sqrt(e[mask].clip(min=0))),
        )
    return data


def load(log, name):
    with np.load(ROOT / (name + ".npz")) as file:
        raw = dict(file)
    g, cross, w = response(log, raw)
    return raw, g, cross


def run():
    log = json.loads((pulse.ROOT / "home.json").read_text())
    raw, g, cross = load(log, "primary")
    rep, h, cross2 = load(log, "repeat")
    d, dd = ranges(g)
    e, ee = ranges(h)
    duplicate = np.column_stack([np.arange(7), np.arange(7)])
    sel = ranges(g, pairs=duplicate)[0]
    reference = ranges(h, pairs=duplicate)[0]
    geometry = compare_model(d, e)
    sensitivity = {
        str(s): compare_model(ranges(g, sigma=s)[0], ranges(h, sigma=s)[0])["3"]
        for s in (0.0, 1.0, 2.0, 3.0, 4.0)
    }
    return dict(
        geometry=geometry,
        clock=self_curve(g),
        clock_repeat=self_curve(h),
        collapsed=compare_model(sel, reference),
        sensitivity=sensitivity,
        cross_response_max=float(max(abs(cross).max(), abs(cross2).max())),
        arms=raw["sites"].tolist(),
        primary_digest=str(raw["preparation_digest"]),
        repeat_digest=str(rep["preparation_digest"]),
    )


if __name__ == "__main__":
    result = run()
    q = result["geometry"]
    print(q["principal"], q["2"], q["3"], q["tetrahedron_gram"])
    print(result["clock"], result["collapsed"]["principal"])
