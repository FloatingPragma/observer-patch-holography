"""One complete turn per bit. Uniform bounds use exact algebra, quadrature is a check."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

import numpy as np
from .. import channel as c

HERE = Path(__file__).resolve().parent
B = c.b.r
A = F(1, 171)
DIRECTIONS = {
    "work": (-1, 0, 1),
    "null": (1, -2, 1),
    "reverse": (1, 0, -1),
    "held": (F(11, 15), F(-4, 5), F(1, 15)),
}


def inputs():
    patch, word, gradient, j = c.launch()
    assert c.material.price.send.step(patch, word)[j] == A
    assert (
        sum(a * a for a in word) == 6
        and sum(a * b for a, b in zip(word, gradient, strict=True)) == 0
    )
    _, volt = c.material.patch()
    means = [
        volt(cols)[c.PAIR] + offset
        for cols in c.material.MATCHED
        for offset in (0, F(-1, 3))
    ]
    assert max(map(abs, means)) < 1
    return means


def bounds(mu, x):
    assert sum(x) == 0
    u = [sign * F(v, 2) for v in x for sign in (-1, 1)]
    assert B.moment(mu, u, 1) == sum(u) == 0
    W = F(5, 4) * B.moment(mu, u, 2)
    assert W == F(25, 2448) * (x[2] - x[0])
    norm = B.ceil_sqrt(B.gram_bound(mu, u, 3))
    first = F(5, 2) * norm * F(25, 4) * B.EPS / (1 - B.EPS)
    binary = F(5, 2) * norm * 24 * A**2
    # Against the frozen decoder, log cosh has only a fourth-order remainder.
    frozen = F(5, 2) * norm * F(256, 12) * A**2
    entropy = F(55, 2) * norm * B.ceil_sqrt(F(1, 2)) * B.EPS / (1 - B.EPS)
    assert first + binary < F(1, 10000)
    return dict(
        direction=list(map(str, x)),
        work=str(W),
        norm=str(norm),
        fisher_error=str(first),
        information_error=str(first + binary),
        frozen_error=str(frozen),
        entropy_error=str(entropy),
    )


def compare(mu, x, s, t=0, n=96, step=A):
    x = np.asarray(x, float)
    d = float(step)
    nodes, weights = np.polynomial.hermite.hermgauss(n)
    weights /= np.sqrt(np.pi)
    means = np.array([0, *mu], float)
    u = np.r_[0, np.kron(x, [-0.5, 0.5])]
    p = np.r_[1 - float(B.EPS), float(B.EPS) * (np.tile([0.25, 1 / 12], 3) + t * u[1:])]
    assert min(p) > 0
    y = np.sqrt(2 * s) * nodes

    def mixture(z):
        return np.exp((z[:, None] * means - means**2 / 2) / s)

    g = mixture(y)
    density = g @ p
    D = g @ u
    first = g @ (p * means) / density
    second = g @ (p * means**2) / density
    # Integration by parts for the slope of location Fisher information.
    J = -2 * (-1 / s + (second - first**2) / s**2) - ((y - first) / s) ** 2
    score = -np.log(density) + y**2 / (2 * s)
    live = np.zeros_like(y)
    frozen = np.zeros_like(y)
    for a in (-d, d):
        ratio = np.log((mixture(y + 2 * a) @ p) / density)
        log_odds = 2 * a * (y + a) / s
        for output, odds in ((live, log_odds - ratio), (frozen, log_odds)):
            output += (np.log(2) - np.logaddexp(0, -odds)) / 2

    def mean(values):
        return float(weights @ (density * values))

    def slope(values):
        return float(weights @ (D * values))

    return dict(
        s=s,
        t=t,
        information=mean(live),
        frozen_rate=mean(frozen),
        work_from_entropy=5 * s / 2 * slope(score),
        work_from_fisher=-5 * s * s / 4 * slope(J),
        work_from_information=-5 * s * s / (2 * d * d) * slope(live),
        work_from_frozen=-5 * s * s / (2 * d * d) * slope(frozen),
    )


def run():
    inputs_file = (c.HERE / "readings.json").read_bytes()
    mu = inputs()
    assert json.loads(inputs_file)["rates"]["matched"]["shifts"] == list(map(str, mu))
    rows = {}
    for name, x in DIRECTIONS.items():
        r = bounds(mu, x)
        samples = []
        for s in (3, 6, 8, 11):
            values = compare(mu, x, s)
            for key in ("fisher", "entropy", "information", "frozen"):
                assert abs(values["work_from_" + key] - float(F(r["work"]))) < float(
                    F(r[key + "_error"])
                )
            samples.append({k: round(v, 10) for k, v in values.items()})
        rows[name] = dict(**r, checks=samples)
    return dict(
        manifest_sha256=B.PIN,
        channel_sha256=sha256(inputs_file).hexdigest(),
        pilot=str(A),
        quadratic_cost="1/6",
        slopes=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep exact checks enabled")
    print(json.dumps(run(), indent=2))
