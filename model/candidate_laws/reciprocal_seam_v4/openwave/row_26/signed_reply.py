"""Predict a three-name comparison at mark 2 from H's two matched runs."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from . import temporal_edge as e
from . import action_flow as f

OUT = Path(__file__).with_suffix(".json")


def correction(live, fresh, hi):
    return -8 * (live - fresh) - (hi - e.J) / 2


def balanced():
    """The 2:1 lottery uses the same 1/6 odd rate for GI and HI."""
    (gi, n), (hi, m) = [e.prepare(F(1, 6), k) for k in ("GI", "HI")]
    assert n == m
    out = dict(hi)
    for word, (v, w) in gi.items():
        e.t.add(out, word, 2 * v, 2 * w)
    return out, 3 * n


def held(family, p):
    """Direct H,G,I product on fresh copies. Site order replaces D,G,H in action_flow."""
    eye = sp.eye(27)
    gh, gi, hi = [sp.Matrix(s.astype(int)) for s in (f.DG, f.GH, f.DH)]

    def pair(swap, rate):
        return ((1 + rate) * eye + (1 - 3 * rate) * swap) / 36

    # Uniform D before DG halves the excess on a pair containing G.
    q = (p + e.J) / 2
    if family == "ordinary":
        incoming = pair(gh, q)
    else:
        other = 2 * e.J - p if family == "hidden" else p
        incoming = (2 * pair(gi, q) + pair(hi, other)) / 3
    turn = (eye + sp.I * gh) / (1 + sp.I)
    at_two = (turn * incoming * turn.H).expand()
    x = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    y = sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]])
    z = sp.diag(1, -1, 0)
    score = sp.kronecker_product(x, y, z)
    return F(sp.trace(at_two * score).expand())


def report():
    raw = e.OUT.read_bytes()
    assert json.loads(raw) == json.loads(json.dumps(e.report(), default=str))
    rows = []
    for family, rates in (
        ("ordinary", (F(1, 6), F(1, 2))),
        ("hidden", (F(5, 24), F(11, 24))),
        ("balanced", (F(1, 6),)),
    ):
        for p in rates:
            if family == "ordinary":
                initial = e.prepare(p, "GH")
            else:
                initial = e.hidden(p) if family == "hidden" else balanced()
            live = e.measure(initial)
            m = live["match"]
            r = e.measure(initial, True)["match"]
            hi = live["second_pair_odds"][2]
            chi = correction(m, r, hi)
            rows.append(
                dict(
                    family=family,
                    p=p,
                    live=m,
                    reset=r,
                    hi_odd=hi,
                    chi=chi,
                    predicted=-chi / 3,
                    product=held(family, p),
                )
            )
    return dict(
        manifest_sha256=e.t.reg.DIGEST,
        temporal_edge_sha256=sha256(raw).hexdigest(),
        scope="GH odd slope per GI odd phase radian at mark 2. No proper duration or strain.",
        readings=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
