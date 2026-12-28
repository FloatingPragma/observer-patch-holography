"""Integer enclosures for killed harmonic measures using previously published columns."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[3] / "observer_trials" / "data"
GATES = (0, 5)
SOURCES = (3, 7)
DOSE = 16384


@cache
def calibration():
    raw = gzip.decompress((DATA / "green-certificate.json.gz").read_bytes())
    cert = json.loads(raw)
    prior = json.loads((DATA / "door-forecast.json").read_bytes())
    assert sha256(raw).hexdigest() == prior["certificateContentsSHA256"]
    ids, edges = cert["ids"], cert["edges"]
    g, f, w = cert["vectors"]
    assert len(set(ids)) == len(ids) == len(edges) == 6426
    assert all(len(row) == 3 for row in edges)
    assert ids[:8] == list(range(8)) and edges[0] == [3, 5, 7]
    assert all(
        i in edges[j] for i, row in enumerate(edges) for j in row if j < len(ids)
    )

    def lap(x):
        y = [*x, 0]
        return [3 * x[i] - sum(y[j] for j in row) for i, row in enumerate(edges)]

    beta = min(lap(w))
    assert min(w) > 0 and beta == prior["barrierMinLaplacian"] > 0
    for s, h in zip(GATES, (g, f)):
        assert (
            max(abs(r - (i == s) * prior["greenScale"]) for i, r in enumerate(lap(h)))
            == 2
        )
    return ids, edges, g, f, w, beta, prior


class Field:
    """Provide a pointwise enclosure and a finite rotating-door count error."""

    def __init__(self, gate, held):
        ids, edges, g, f, w, beta, _ = calibration()
        if set(held) == set(GATES):
            denominator = g[0] * f[5] - f[0] * g[5]
            a, b = (f[5], -g[5]) if gate == 0 else (-f[0], g[0])
            numerator = [a * x + b * y for x, y in zip(g, f)]
        else:
            assert held == (gate,)
            numerator = g if gate == 0 else f
            denominator = numerator[gate]
        assert denominator > 0 and all(
            numerator[u] == denominator * (u == gate) for u in held
        )
        z = [*numerator, 0]
        forwarding = [i for i in range(len(ids)) if i not in held]
        r = max(abs(3 * z[i] - sum(z[j] for j in edges[i])) for i in forwarding)
        # The discrete maximum principle with positive barrier w bounds every
        # interior error by r*w[i]/(beta*denominator), with zero boundary error.
        q = [r * v if i not in held else 0 for i, v in enumerate(w)] + [0]
        self.scale = beta * denominator
        self.radius = sum(
            max(abs(z[j] - z[i]) * beta + q[i] + q[j] for j in edges[i])
            for i in forwarding
        )
        self.middle = [beta * v for v in numerator]
        self.error = q
        self.residual = Fraction(r, denominator)

    def limits(self, source_index, count):
        middle, err = self.middle[source_index], self.error[source_index]
        return [
            max(0, ceil(Fraction(count * (middle - err) - self.radius, self.scale))),
            min(
                count, floor(Fraction(count * (middle + err) + self.radius, self.scale))
            ),
        ]

    def value(self, source_index):
        return str(Fraction(self.middle[source_index], self.scale))

    def describe(self):
        return dict(
            maxValueError=str(Fraction(max(self.error), self.scale)),
            maxInteriorLaplacianResidual=str(self.residual),
            finiteCountError=str(Fraction(self.radius, self.scale)),
            shares={str(s): self.value(s) for s in (*GATES, *SOURCES)},
        )


def fields():
    return {(g, held): Field(g, held) for held in ((0,), (5,), GATES) for g in held}


if __name__ == "__main__":
    for (g, held), h in fields().items():
        print(held, g, [h.limits(s, DOSE) for s in SOURCES])
