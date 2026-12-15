"""Certify the sign for every fixed linear launch mixing compatible with two surveys."""

from functools import cache
import json
from pathlib import Path
import sympy as s
from . import angular_form as a

OUT = Path(__file__).with_suffix(".json")


def trace(x):
    return x.trace().expand()


def gradient(k):
    """Derivative of the scalar at the centre, paired by tr(D dK)."""
    v = (a.jets() @ a.launch()).expand()
    q = s.re((v.conjugate() @ k @ v.T).expand())
    j = q[1:4, 1:4]
    w = q[1:4, 0]
    m = q[0, 0]
    inv = a.simplified(a.M.inv())
    z = trace(inv @ (m * j - w @ w.T))
    dz = s.zeros(5)
    dz[0, 0] = trace(inv @ j)
    dz[0, 1:4] = -w.T @ inv
    dz[1:4, 0] = -inv @ w
    dz[1:4, 1:4] = m * inv
    # Logarithmic derivative of det(q) m z / det(q[:4,:4])².
    g = (q.inv(method="DM") + dz / z).as_mutable()
    g[0, 0] += 1 / m
    g[:4, :4] -= 2 * q[:4, :4].inv(method="DM")
    factor = s.radsimp(
        8 * a.det(a.M) * a.det(q) * m * z / a.det(q[:4, :4]) ** 2
    ).expand()
    return (factor * v.T @ a.simplified(g) @ v.conjugate()).expand()


def projections(k):
    """Project onto the support and the diagonal there, without eigenvectors."""
    cols = k[:, :3]
    proj = (cols @ (cols.H @ cols).expand().inv() @ cols.H).expand()
    assert (proj @ k).expand() == k
    basis = [proj, k, (k @ k).expand()]
    gram = s.Matrix([[trace(x @ y) for y in basis] for x in basis])
    assert gram.det() > 0
    inv = gram.inv()

    def split(d):
        b = (inv @ s.Matrix([trace(x @ d) for x in basis])).expand()
        diag = sum((t * x for t, x in zip(b, basis, strict=True)), s.zeros(5)).expand()
        return diag, (proj @ d @ proj - diag).expand()

    return split


@cache
def certificate():
    k, h = a.e.group(12, "CD")
    k = k + a.REF * h
    g = gradient(k)
    assert g == g.H
    split = projections(k)
    d0, d1 = split(g)
    h0, h1 = split(h)
    assert h0 + h1 == h
    centre = trace(d0 @ h0)
    error2 = (trace(d1 @ d1) * trace(h1 @ h1)).expand()
    lo, hi = s.Rational(58, 1000), s.Rational(115, 1000)
    for distance in (centre - lo, hi - centre):
        assert a.sign(distance) > 0 and a.sign(distance**2 - error2) > 0
    return g, centre, error2


def report():
    g, mean, width2 = certificate()
    h = a.e.group(12, "CD")[1]
    return dict(
        manifest_sha256=a.m.reg.DIGEST,
        scope="First derivative on the angular pilot. Fixed complex-linear mixing, exact reference comparisons.",
        centre=float(mean.evalf(35)),
        radius=float(s.sqrt(width2).evalf(35)),
        certified_open_interval=["58/1000", "115/1000"],
        pilot=float(trace(g @ h).evalf(35)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
