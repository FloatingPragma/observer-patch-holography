"""Calibrate with one delay and test the others without refitting."""

import numpy as np
from scipy.special import logsumexp
from .forecast import prob, natural
from .records import require

N = 16384
THRESH = np.log(1000)
EPS = 1.0e-10


def likelihood(answer, y, margin=0.0):
    z = np.where(y, np.asarray(answer), 1.0 - np.asarray(answer)) + margin
    if np.min(z) <= 0:
        raise ValueError("zero or unresolved observed probability")
    return np.log(z).sum(axis=-1)


def circle(xs, y, q, transfer=False):
    """Bound each phase bin, including continuous angles between grid points."""
    a = np.array([q * x["turns"] + x["rotor"] for x in xs])
    d = np.array([x["d"] for x in xs])
    if transfer:
        d = np.ones_like(d)
    v = np.array([x["contrast"] for x in xs])
    require(all(x["same"] for x in xs), "unrecombined flux")
    angles = 2 * np.pi * np.arange(N) / N
    log, upper = [], []
    for block in np.split(angles, 128):
        p = 0.5 + 0.5 * v * np.cos(a - block[:, None] * d)
        log.append(likelihood(p, y, -EPS))
        upper.append(likelihood(p, y, EPS + v * np.abs(d) * np.pi / (2 * N)))
    vals = np.concatenate(log)
    cap = np.concatenate(upper)
    peak = angles[np.argmax(vals)]
    mixture = logsumexp(vals) - np.log(N) - 1.0e-6
    keep = mixture - cap <= THRESH
    if not keep.any():
        raise ValueError("empty confidence set")
    differences = np.angle(np.exp(1j * (angles[keep] - peak)))
    lower, high = peak + differences.min() - np.pi / N, peak + differences.max() + np.pi / N
    arcs = int((keep & ~np.roll(keep, 1)).sum())
    return dict(
        peak=float(peak),
        interval=[float(lower), float(high)],
        segments=arcs,
        theory_in=bool(keep[round(natural(q) * N / (2 * np.pi)) % N]),
        max_log_upper=float(cap.max() + 1.0e-6),
    )


def predict_all(xs, q, **options):
    return np.array([prob(x, q, **options) for x in xs])


def values(rows, q):
    return [x["pred"][q + 1] for x in rows], np.array([x["y"] for x in rows], bool)


def measure(rows):
    # Source and destination estimates do not depend on the assumed
    # representation. Use only incoming measurements before capture.
    entry = {}
    for name, var in [("source", 4.5), ("destination", 9.0)]:
        q = float(np.mean([r["pred"][0][name] for r in rows]))
        pad = float(4 * np.sqrt(var / len(rows)))
        entry[name] = [q, q - pad, q + pad]
    return entry


def evaluate(sets, cases):
    source0 = measure(sets[0])["source"][0]
    q = min([-1, 0, 1], key=lambda s: abs(s - source0))
    x0, y0 = values(sets[0], q)
    fit = circle(x0, y0, q)
    output = dict(calibrated_charge=q, calibration=fit, groups=[])
    for (arm, route, n), rows in zip(cases, sets, strict=True):
        require(len(rows) == n, "wrong number of trials")
        tag = dict(minus=-1, plus=1, neutral=0, erased=-1, idle=-1)[arm]
        xs, y = values(rows, tag)
        theory = predict_all(xs, tag, erase=arm == "erased", omega=0 if arm == "idle" else None)
        v = float(np.sum(theory * (1 - theory)))
        residual = float((y.sum() - theory.sum()) / np.sqrt(v))
        num = likelihood(theory, y, -EPS)
        other = {
            "fair": 0.5,
            "no_free": predict_all(xs, tag, omega=0.0),
            "full": predict_all(xs, tag),
            "forget_ledger": predict_all(xs, tag, forget=True),
        }
        report = dict(
            arm=arm,
            route=route,
            n=n,
            observed=int(y.sum()),
            predicted=float(theory.sum()),
            residual=residual,
            charge=measure(rows),
            visibility=[
                float(np.mean([x["contrast"] for x in xs])),
                float(np.exp(-xs[0]["info"] / 12)),
            ],
            log_e={
                name: float(num - likelihood(model, y, EPS) - 1.0e-6) for name, model in other.items()
            },
        )
        output["groups"].append(report)
    # From here all predictions use only the calibrated sign or the
    # explicitly predicted negative sign, which must be compared.
    require(q == -1, "inconsistent calibration")
    xs, y = values(sets[0] + sets[1] + sets[2], q)
    output["phase"] = circle(xs, y, q)
    theory = predict_all(xs, q)
    rival = {
        "erased": 0.5,
        "no_free": predict_all(xs, q, omega=0.0),
        "no_rotation": np.array(
            [0.5 + 0.5 * x["contrast"] * np.cos(x["rotor"] - x["d"] * natural(q)) for x in xs]
        ),
        "no_disturbance": predict_all(xs, q, ignore=True),
        "marginal": predict_all(xs, q, blind=True),
        "no_rotor": predict_all(xs, q, no_rotor=True),
    }
    num = likelihood(theory, y, -EPS)
    output["pooled"] = {k: float(num - likelihood(v, y, EPS) - 1.0e-6) for k, v in rival.items()}
    xt, yt = values(sets[0] + sets[1], q)
    require(all(z["moves"] == 2 for z in xt), "transfer count")
    output["transfer_log_e"] = float(
        likelihood(predict_all(xt, q), yt, -EPS) - circle(xt, yt, q, True)["max_log_upper"]
    )
    xh, yh = values(sets[1] + sets[2], q)
    base = likelihood(0.5, yh, EPS)
    output["held"] = {
        k: float(likelihood(predict_all(xh, q, omega=w), yh, -EPS) - base - 1.0e-6)
        for k, w in [("fixed", natural(q)), ("calibrated", fit["peak"])]
    }
    return output


def deposits(y, p):
    # Direct convolution of independent Bernoulli factors.
    dist = np.ones(1)
    for x in p:
        dist = np.convolve(dist, np.array([1 - x, x]))
    n = int(np.sum(y))
    require(abs(dist.sum() - 1) < 1.0e-10, "unresolved convolution")
    return dict(
        observed=n,
        expected=float(np.sum(p)),
        n=len(y),
        z=float((n - np.sum(p)) / np.sqrt(np.dot(p, 1 - p))),
        exact=float(min(1.0, 2 * min(dist[: n + 1].sum(), dist[n:].sum()))),
    )
