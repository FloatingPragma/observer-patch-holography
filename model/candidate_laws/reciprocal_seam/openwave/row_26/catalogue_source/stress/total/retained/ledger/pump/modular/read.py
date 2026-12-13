"""The measured mode, the blank score, and the obstruction on larger cuts."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from sympy import Matrix, diag, eye

from .. import read as pump

HERE = Path(__file__).resolve().parent
W = 722
N = 512
STEP = Q(1, 640)
PROB = Q(1, 1024)


def source(document):
    p, C, A = pump.chart()
    u = eye(C.cols)[:, 0] - eye(C.cols)[:, 1]
    d = C * u
    assert A * u == u and C.T * d == 6 * u and d.dot(d) == 12
    support = [j for j, x in enumerate(d) if x]
    assert len(support) == 12
    points = []
    moment = Matrix.zeros(2)
    for row in document["paths"]:
        m, n, w = row["m"], row["n"], Q(row["weight"])
        # P=X-Y, X=d.E, Y=u.AB
        x, y = Q(m, 3) + n, -2 * m
        Y = Q(u.dot(A * u)) * y
        z = Matrix([x * d.dot(d) - Y, Y])
        assert z.dot(diag(1, 5) * z) == 432 * W
        assert Q(row["history"][-1]["outside_to_field"]) == W
        points.append((z, w))
        moment += w * z * z.T
    assert sum(w for _, w in points) == 1
    assert moment == 216 * W * diag(1, Q(1, 5))
    step = Matrix([[2, 5], [-1, 2]]) / 3
    assert step * moment * step.T == moment
    # All contact and face weights stay nonnegative, including both
    # endpoint conventions for assigning the mixed term.
    a, b, c = map(Q, document["second_moments"])
    for share in (0, Q(1, 2), 1):
        electric = (a - share * b / 3) / 36
        magnetic = (c - 2 * (1 - share) * b) / 36
        assert electric > 0 and magnetic > 0 and 12 * electric + 2 * magnetic == W
        if share == Q(1, 2):
            assert 12 * electric == 2 * magnetic == 361
    return dict(
        faces=p["ids"][:2],
        taps=support,
        signed_centres=[[int(z[0]), int(z[1]), str(w)] for z, w in points],
        electric_half_split=361,
        magnetic_half_split=361,
        work=W,
        score_nats="722/sqrt(5)",
    )


def errors():
    lo = Q(2236067, 1000000)
    hi = lo + Q(1, 1000000)
    assert lo**2 < 5 < hi**2
    # Each normalized shift satisfies mu^2 <= 4W/Omega.
    # Matrix of means has P^2+5Y^2=432W and blank P variance 108 Omega.
    R = 4 * W / lo
    assert R < 36**2
    assert 32767 * STEP > 51 and 32768 * STEP < 52
    assert 52**2 / 2 + 10 < 1400 and 38**2 / 2 + 1 < 1000
    # Symmetric hidden signs give an even likelihood. Use cosh(R/N).
    x = Q(13, 5)
    assert R / N < x
    series = sum(x ** (2 * i) / factorial(2 * i) for i in range(10))
    assert series + x**20 / factorial(20) / (1 - x**2 / (21 * 22)) < 7
    gram = Q(7 - 1, 4)
    assert Q(51, 2) ** 2 > 1 + R / 2 and Q(151, 100) ** 2 > 1 + R / (2 * N)

    def rounding(mean):
        return STEP * (1 + mean) + STEP**2 + Q(1, 10**17)

    one = rounding(Q(51, 2))
    pooled = rounding(Q(151, 100)) + gram * PROB / (1 - PROB)
    assert one < Q(42, 1000) and pooled < Q(55, 10000) < W / hi / N / 100
    assert W / hi > 322 and W / lo < 323
    return dict(
        bits=16,
        pitch=str(STEP),
        single_right_error_below="0.042",
        pooled_copies=N,
        reference_probability=str(PROB),
        pooled_two_sided_error_below="0.0055",
        pooled_relative_error_below="0.01",
    )


def run(full=False):
    raw = (pump.HERE / "readings.json").read_bytes()
    report = json.loads(raw)
    assert report == pump.run(full)
    return dict(
        release=report["release"],
        run=report["run"],
        manifest_sha256=report["manifest_sha256"],
        pump_sha256=sha256(raw).hexdigest(),
        source=source(report),
        codes=errors(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    data = run(opts.full)
    if opts.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified the confined score and its finite readout.")
    else:
        print(json.dumps(data, indent=2))
