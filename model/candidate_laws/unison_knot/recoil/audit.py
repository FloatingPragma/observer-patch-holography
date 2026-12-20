"""Port 5 replication and threshold diagnostics. Keep the two samples separate."""

from itertools import product
from math import sqrt
import json
import numpy as np
from scipy.stats import binom, binomtest, norm
from ...unison_reply import packet
from .. import cross, predict
from . import acquire, read, repeat


def interval(p, j, brackets):
    e = read.level(j)
    dirs = {12: read.BASIS, 3: read.ports.pulse(p, e / 3) @ read.BASIS}
    table = predict.joint(dirs, read.PAIRED)
    marginal = table.sum(0)
    expected = np.r_[marginal[0], table[0] / marginal]
    bands = np.array([brackets[p, j, w] for w in ("B", "plus", "minus")])
    if np.any(bands[:, 1] - bands[:, 0] != 2.0**-repeat.STEPS):
        raise ValueError("probe count")
    outer = bands + np.array([-1e-9, 1e-9])
    # All extrema of a separately affine function are attained at corners.
    values = [b * (1 - 2 * c) + (1 - b) * (2 * d - 1) for b, c, d in product(*outer)]
    return dict(
        port=p,
        j=j,
        expected=expected.tolist(),
        probabilities=bands.tolist(),
        covers=bool(np.all((outer[:, 0] <= expected) & (expected <= outer[:, 1]))),
        predicted=read.quadrature(p, e),
        minus_ab=[float(min(values)), float(max(values))],
    )


def residual_tail(n, threshold):
    """Diagnostic under planned independent Gaussian and detector draws.

    X is a signed mean of n binary products. Y is six times the
    work half difference. Evaluate Pr(|X-F(Y)| >= threshold).
    On [-2,2] both sines in F increase. Bound the far Gaussian tails
    separately. This is a numerical diagnostic, not a certified bound.
    """
    y_std = sqrt(3 / n)
    x = np.arange(n + 1) * 2 / n - 1
    weights = binom.pmf(np.arange(n + 1), n, (1 + read.quadrature(5, 0.4)) / 2)
    u = float(np.linalg.norm(read.ports.P[5] @ read.T) ** 2)
    v = float(np.linalg.norm(read.ports.Q[5] @ read.D) ** 2)

    def inverse(t):
        lo = np.full_like(t, -2.0)
        hi = -lo
        for _ in range(57):
            y = (lo + hi) / 2
            a = (u + v - 2 * u * v) * np.sin(y / 3) + u * v * np.sin(2 * y / 3)
            lo = np.where(a < t, y, lo)
            hi = np.where(a < t, hi, y)
        return (lo + hi) / 2

    low = norm.cdf((inverse(x - threshold) - 0.4) / y_std)
    high = norm.sf((inverse(x + threshold) - 0.4) / y_std)
    return float(weights @ (low + high)), float(2 * norm.sf(1.6 / y_std))


def panel(data):
    x = []
    w = []
    groups = []
    for j in (-3, 3):
        obs = np.array(data[5, j])
        if len(obs) != acquire.N:
            raise ValueError("trial count")
        work, a, b = obs.T
        signed = -np.sign(j) * a * b
        x.extend(signed)
        w.append(float(work.mean()))
        groups.append(
            dict(
                j=j,
                minus_ab=float((-a * b).mean()),
                work=w[-1],
                p_sign=float(np.mean(signed > 0)),
            )
        )
    n = len(x)
    mean = float(np.mean(x))
    target = read.quadrature(5, 0.4)
    delta = (w[1] - w[0]) / 2
    measured = read.quadrature(5, 6 * delta)
    tail, err = residual_tail(n, abs(mean - measured))
    return dict(
        n=n,
        groups=groups,
        signed=mean,
        se=float(np.std(x, ddof=1) / sqrt(n)),
        predicted=target,
        work_half_gap=delta,
        work_se=sqrt(3 / n) / 6,
        from_work=measured,
        binomial_p=float(
            binomtest(int(np.sum(np.array(x) > 0)), n, (1 + target) / 2).pvalue
        ),
        residual_tail=tail,
        truncation=err,
    )


def report():
    original, _, _ = read.observations()
    reference = cross.calibration()[-1]
    data = {key: [] for key in repeat.PANELS}
    brackets = {key: [0.0, 1.0] for key in repeat.blocks()}
    probes = 0
    for p, j, case, draws, arm in repeat.load():
        _, t, h = arm
        read.check(arm, p, j, reference, False)
        if isinstance(case, int):
            if draws is not None or case != 321 + len(data[p, j]):
                raise ValueError("mislabeled trial")
            w = (t["lo"][1, 2] + t["hi"][1, 2] + 1) / 12
            data[p, j].append([w, h[1, 12], h[1, 3]])
        else:
            if list(np.flatnonzero(h[1])[[2, 6]]) != [3, 12]:
                raise ValueError("read mask")
            b = brackets[p, j, case]
            mid = sum(b) / 2
            if draws != repeat.inputs(case, mid):
                raise ValueError("bisection")
            b[int(repeat.response(case, h) < 0)] = mid
            probes += 1
    return dict(
        original=panel(original),
        replication=panel(data),
        probes=probes,
        receipts=[packet.digest(book) for book in (acquire.BOOK, repeat.BOOK)],
        checks=[interval(p, j, brackets) for p, j in acquire.SERIES],
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
