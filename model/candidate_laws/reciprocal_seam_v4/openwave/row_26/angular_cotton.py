"""A local unit change cannot turn this angular metric into a round spatial patch."""

from functools import cache
import json
from pathlib import Path
import numpy as np
import sympy as s
from . import angular_form as a

OUT = Path(__file__).with_suffix(".json")


@cache
def certificate():
    """Distinct principal curvatures and nonstationary normal scale at the centre."""
    k, h = a.e.group(12, "CD")
    v = (a.jets() @ a.launch()).expand()
    q = s.re((v.conjugate() @ (k + a.REF * h) @ v.T).expand())
    m = q[0, 0]
    w = q[1:4, 0]
    sub = (m * q[1:4, 1:4] - w @ w.T).expand()
    # The eigenvalues of g relative to M are positive. Scaling all by m²
    # avoids divisions. A nonzero discriminant certifies distinct roots.
    x = s.Symbol("x")
    poly = a.det(sub - x * a.M)
    c3, c2, c1, c0 = s.Poly(poly, x).all_coeffs()
    discriminant = (
        c2**2 * c1**2
        - 4 * c3 * c1**3
        - 4 * c2**3 * c0
        - 27 * c3**2 * c0**2
        + 18 * c3 * c2 * c1 * c0
    ).expand()
    assert a.sign(discriminant) == 1
    # Cramer's rule to test the covector b multiplied by m det(A).
    mat = q[:4, :4]
    d = a.det(mat)
    cramer = []
    for i in range(1, 4):
        t = mat.copy().as_mutable()
        t[:, i] = q[:4, 4]
        cramer.append(a.det(t))
    b = (d * w - 2 * m * a.M @ s.Matrix(cramer)).expand()
    signs = list(map(a.sign, b))
    assert any(signs)
    return signs


def curvature(p):
    """Build principal directions in the orthonormal input chart."""
    m = a.m
    k, h = a.e.group(12, "CD")
    u = m.settings()
    form = (u.conj() @ np.array(k + p * h, complex) @ u.T).real
    x = m.CENTRE
    j = np.vstack(
        (m.feature(x), np.column_stack((np.zeros(3), np.eye(3), 2 * x)), np.eye(5)[-1])
    )
    q = j @ form @ j.T
    mass = q[0, 0]
    w = q[1:4, 0]
    g = q[1:4, 1:4] / mass - np.outer(w, w) / mass**2
    alpha2 = 4 * np.linalg.det(form) / (mass * np.linalg.det(q[:4, :4]))
    b = w / mass - 2 * np.linalg.solve(q[:4, :4], q[:4, 4])[1:]
    vals, basis = np.linalg.eigh((g + g.T) / 2)
    lam = 1 / vals
    comp = (b @ basis) / np.sqrt(vals)
    norm = (
        4 * alpha2 * np.linalg.norm(comp * lam * (np.roll(lam, 1) - np.roll(lam, -1)))
    )
    return np.sqrt(alpha2) * lam, norm


def report():
    samples = [curvature(p) for p in a.DIALS]
    return dict(
        scope="Conformal obstruction on the signed CD geometry at the pilot centre.",
        manifest_sha256=a.m.reg.DIGEST,
        p=list(map(str, a.DIALS)),
        reference_discriminant_positive=True,
        reference_covector_signs_oblique=certificate(),
        principal_curvatures=[v.tolist() for v, _ in samples],
        cotton_norm=[float(n) for _, n in samples],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
