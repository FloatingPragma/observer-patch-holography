"""An electric cut at the third home and a central energy measurement."""

import numpy as np
from ..chime import ports
from ..unison import observer
from ..unison_loom.connection import Mesh, central
from ..unison_weave.law import setup
from .records import require
from .forecast import prob


def at15(lo, hi, close, neighbours):
    # No assignment, phase, deposit, hand or background model.
    signs = np.where(np.array(neighbours) > 15, 1, -1)
    first = close[2] @ signs
    all7 = (close[2:].sum(axis=0) + 0.5 * (lo[3:] + hi[3:]).sum(axis=0)) @ signs
    return float(first), float(all7 / 7)


def measured(sample):
    # receive() checks the private seal at this home before scoring.
    p = next(p for p in observer.packets(*sample) if p["home"] == 15)
    require(p["opening"] == 1 and (p["codes"][2::3] // 3 % 3 == 1).all(), "other load change at 15")
    return at15(p["lo"], p["hi"], p["close"], p["neighbors"])


def work(d, q):
    # These are kinetic readings in central units, not mechanical work
    # supplied by a reset controller. The first charge is unconditioned.
    series = d["series"]
    m = Mesh(d["log"])
    angles = (series["lo"][0] - series["hi"][0]) / np.sqrt(12)
    link = np.stack([ports.pulse(i, x) for i, x in zip(setup(d["log"])[-1], angles, strict=True)])
    E = np.zeros_like(link)
    ids = [m.ends.tolist().index(x) for x in [[0, 4], [3, 4]]]
    measured = []
    predicted = []
    for t in (0, 1):
        a, b = ids
        require(d["gains"][t, a] == 2 * t - 1 and d["gains"][t, b] == 0, "unplanned gain")
        link, E = m.step(link, E, d["gains"][t])
        e = central(E)[ids]
        value = e**2 / 2
        if not t:
            value[0] = 0.25 * (e[0] ** 2 + (e[0] - q) ** 2)
        predicted.append(value)
        measured.append(
            0.25 * series["close"][t, ids] * (series["lo"][t + 1, ids] + series["hi"][t + 1, ids])
        )

    def changes(v):
        return np.array([v[0], v[1] - v[0]]).ravel().tolist()

    return [changes(predicted), changes(measured)]


def average(values):
    mean = np.mean(values, axis=0)
    sem = np.std(values, axis=0, ddof=1) / np.sqrt(len(values))
    return np.array([mean, sem]).tolist()


def evidence(p, z, q, variance, rival):
    def density(w):
        a = np.exp(-z * z / (2 * variance))
        b = np.exp(-((z - q) ** 2) / (2 * variance))
        return (1 - w) * a + w * b

    return float(np.sum(np.log(density(p)) - np.log(density(rival))))


def summarize(out, arm, cal):
    q = dict(minus=-1, plus=1, neutral=0, erased=-1)[arm]
    fixed = np.array([prob(x["x"], q) for x in out])
    calp = np.array([prob(x["x"], q, omega=cal) for x in out])
    theory = np.full(len(out), 0.5) if arm == "erased" else fixed
    y = np.array([row["y"] for row in out])
    fit = np.stack([row["work"] for row in out])
    rec = dict(
        n=len(y),
        shifted=sum(int(row["flip"]) for row in out),
        observed=int(y.sum()),
        expected=float(theory.sum()),
        work_predicted=fit[:, 0].mean(0).tolist(),
        work_measured=fit[:, 1].mean(0).tolist(),
        work_residual=average(fit[:, 1] - fit[:, 0]),
    )
    for j, key in enumerate(("first", "repeated")):
        v = 9.0 if j == 0 else 9.0 / 7
        z = np.array([row["z"][j] for row in out])
        t = q * (fixed - 0.5) * (z - q * 0.5) / v
        x = rec[key] = dict(
            residual=average(z - q * theory),
            noise=average(z - q * y),
            variance=float(np.var(z - q * y, ddof=1)),
            fair=evidence(theory, z, q, v, 0.5),
            reversed=evidence(theory, z, q, v, 1 - fixed),
            coherent=evidence(theory, z, q, v, fixed),
            randomized=float(np.sum(t - np.log(np.cosh(t)))),
        )
        if arm == "minus":
            x["transfer"] = evidence(calp, z, q, v, 0.5)
    return rec
