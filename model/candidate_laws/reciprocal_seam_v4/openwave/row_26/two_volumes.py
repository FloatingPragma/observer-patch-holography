"""Two independent regional volumes restricted by measured local information."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import boundary_signals as b
from . import nested_stress as ns

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
ERR = (71000, 20100, 40100)
J_STOPS = (F("-.00136134174"), F("-.00147740787"))


def hidden():
    """Select an exactly blind tangent near the numerical entropy maximizer."""
    bank = b.moments()

    def flat(z):
        z = np.concatenate(
            [b.discarded(x, i).ravel() for x in (z, b.step(z, 0)) for i in (0, 4)]
        )
        return np.r_[z.real, z.imag].astype(np.int64)

    rows = [flat(z) for z in bank]
    gram = Matrix(
        11,
        11,
        lambda i, j: sum(
            int(x) * int(y) for x, y in zip(rows[i], rows[j], strict=True) if x and y
        ),
    )
    probe = b.h.h.moments(5)[:, :6]
    ranks = [gram.row_join(probe[:, :k]).rank() for k in range(7)]
    assert ranks == [8, 8, 8, 8, 8, 9, 10]
    A = gram.row_join(probe[:, 4:6]).T
    rhs = Matrix([0] * 11 + [4**n * w for n, w in enumerate(J_STOPS, 4)])
    ids = list(A.rref()[1])
    x = A[:, ids].solve(rhs)
    assert A[:, ids] @ x == rhs
    return sum(float(v) * bank[i] for v, i in zip(x, ids, strict=True)), ranks


def interval(j, y, e):
    ratios = [F(j + x, y + z) for x, z in product((-e, e), repeat=2)]
    assert abs(y) > e
    return [min(ratios), max(ratios)]


def read():
    j, ranks = hidden()
    y = 2 * ns.direction() / ns.DEN
    states, gates = b.sr.inputs()
    ref = states["reference"]
    assert np.linalg.norm(ref + j - b.fit()[0]) < 1e-8
    assert min(b.weights(ref + j)) > 0.006

    def measure(d):
        r = b.h.h.signals(d, gates)
        w = r[b.h.STOPS] @ b.h.coefficients()
        s = b.responses(d, True)[8]
        return np.rint(SCALE * np.array([w, r[4], s])).astype(int).tolist()

    rows = [measure(x) for x in (j, y)]
    bounds = [
        interval(*pair, e) for pair, e in zip(zip(*rows, strict=True), ERR, strict=True)
    ]
    (lo, hi), (_, c), (s_min, _) = bounds
    assert c < F("10.56") < F("13.47") < lo < hi < F("13.88") < F("15.22") < s_min
    return dict(
        sources={
            p.name: sha256(p.read_bytes()).hexdigest() for p in (b.OUT, ns.OUT, b.h.OUT)
        },
        rank_reset_then_returns=ranks,
        J_selection=list(map(str, J_STOPS)),
        scale=SCALE,
        columns=["whole_modular", "return4", "signed18"],
        error=list(ERR),
        J=rows[0],
        Y=rows[1],
        ratio_intervals=[list(map(str, r)) for r in bounds],
        physical_volume_changes=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
