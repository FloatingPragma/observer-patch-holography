"""Two steady entropy gains above one bit with identical exterior marginals."""

import json
from pathlib import Path
import numpy as np
from flint import arb, ctx, fmpz_mat

from . import shared_source as src
from . import regional_null as reg

OUT = Path(__file__).with_suffix(".json")
LOW, HIGH = 1 / 4096, 1 / 2


def differences():
    z = 816 * src.launch_directions()["F"]
    v, _ = reg.directions()
    f = np.rint(z.real) + 1j * np.rint(z.imag)
    assert np.max(abs(z - f)) < 1e-10
    return {"F": f, "minus_V0": -v}


def check(d):
    assert np.array_equal(d, d.conj().T) and d.trace() == 0
    assert np.array_equal(src.F @ d, d @ src.F)
    for u in (src.ID, src.B):
        for h in reg.nb.basis([0, 1, 4, 5]):
            assert np.vdot(h, u @ d @ u.conj().T) == 0


def bounds(d):
    """Isolate the Hermitian spectrum via integer realification."""
    check(d)
    a, b = d.real, d.imag
    m = np.block([[a, -b], [b, a]])
    assert np.array_equal(m, np.rint(m))
    p = fmpz_mat(m.astype(int).tolist()).charpoly()
    with ctx.workprec(192):
        roots = p.complex_roots()
        assert len(roots) == 20 and all(k == 2 and x.imag.contains(0) for x, k in roots)
        plus = [x.real for x, _ in roots if x.real > 0]
        minus = [-x.real for x, _ in roots if x.real < 0]
        assert len(plus) + len(minus) == 20

        def entropy(q):
            s = sum(q)
            return -sum((x / s) * (x / s).log() for x in q)

        difference = entropy(plus) - entropy(minus)
        half = arb(2).log() + difference / 2
        gain = half - entropy([arb(LOW), arb(1 - LOW)]) - arb(LOW) * difference
        price = (arb(HIGH) - arb(LOW)) * arb(float(np.vdot(src.Q, d).real)) / sum(plus)
        return gain, price


def arm(d, t):
    x, v = np.linalg.eigh(d)
    hi, lo = np.maximum(x, 0), np.maximum(-x, 0)
    return (v * (t * hi / hi.sum() + (1 - t) * lo / lo.sum())) @ v.conj().T


def trial(d, t):
    a = arm(d, t)
    exterior = np.diag([int(w[0] == w[1]) for w in src.WORDS])
    held = src.P[1] @ src.P[3]
    out = dict(
        entropy=src.entropy(a),
        exchange=float(np.vdot(src.Q, a).real),
        exterior_12_equal=float(np.vdot(exterior, a).real),
        double_odd_B=float(np.vdot(held, a).real),
        readings={},
    )
    for j in (2, 3):
        p = np.einsum("aij,ji->a", src.panel(j), a).real
        y = src.recover(j, p)
        assert abs(src.entropy(y) - out["entropy"]) < 1e-10
        assert abs(np.vdot(held, y) - out["double_odd_B"]) < 1e-11
        out["readings"][j] = p.tolist()
    return out


def receipt():
    rows = {}
    for key, d in differences().items():
        ds, dq = bounds(d)
        rows[key] = dict(
            lo=trial(d, LOW),
            hi=trial(d, HIGH),
            change=float(ds),
            price_change=float(dq),
        )
    return rows


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
