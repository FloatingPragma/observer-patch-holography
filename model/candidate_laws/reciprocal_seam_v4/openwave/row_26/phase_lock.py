"""One separate C sign fixes the three bright gains and their relative phases."""

import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np
import sympy as sy

from . import angular_meter as meter
from . import exchange_form as e

OUT = Path(__file__).with_suffix(".json")


def matrix(x):
    def entry(v):
        a, b = v.as_real_imag()
        return acb(arb(str(a)), arb(str(b)))

    return acb_mat([[entry(z) for z in row] for row in x.tolist()])


def bright(x):
    """Isolate all roots exactly, then enclose the three bright projectors."""
    assert x == x.H
    roots = x.charpoly().as_poly().set_domain(sy.QQ).intervals(eps=sy.Rational("1e-24"))
    assert roots[0] == ((0, 0), 2) and len(roots) == 4
    assert all(lo > 0 and mult == 1 for (lo, _), mult in roots[1:])
    w = [arb(str(lo)).union(arb(str(hi))) for (lo, hi), _ in roots[1:]]
    op = matrix(x)
    eye = matrix(sy.eye(5))

    def projector(i):
        p = op * (1 / w[i])
        for j in range(3):
            if j != i:
                p = p * (op - eye * w[j]) * (1 / (w[i] - w[j]))
        return p

    return w, [projector(i) for i in range(3)]


def certify(k, c, h):
    with ctx.workprec(144):
        bright(k - c)  # both C and D are positive on this reference
        _, m = bright(k)
        vals, b = bright(c)
        assert vals[2] - vals[1] > arb(".199")
        assert all((h @ v).expand().is_zero_matrix for v in k.nullspace())
        overlaps = []
        for proj in m:
            block = proj * b[2]
            w = sum(block[j, j] for j in range(5))
            assert 0 in w.imag and w.real > arb(".0092") and w.real.rad() < arb("1e-16")
            overlaps.append(float(w.real))
    return overlaps


def record():
    k0, h = e.group(12, "CD")
    c0, t = e.group(12, "C")
    k, c = (k0 + h / 3).expand(), (c0 + t / 3).expand()
    overlaps = certify(k, c, h)
    eig, cols = np.linalg.eigh(np.array(k, complex))
    val, vec = np.linalg.eigh(np.array(c, complex))
    v = vec[:, -1]
    phase = v[np.argmax(abs(v))]
    v = v * (phase.conjugate() / abs(phase))
    old = json.loads(meter.OUT.read_bytes())
    a, b = (
        np.array(old[name][0]) + 1j * np.array(old[name][1])
        for name in ("signal", "reference")
    )

    def replay(u):
        y = u @ v
        same = meter.read(y, y)[1, 2:4]
        cd = meter.read(u @ a, u @ b)[:, 2:4].sum(axis=1)
        return dict(
            C_D=same.tolist(),
            CD_reference=float(sum(same)),
            CD_holdout=cd.tolist(),
            slope=float(meter.estimate(cd, old["weights"])),
        )

    ref = replay(np.eye(5))
    flipped = replay(np.eye(5) - 2 * np.outer(cols[:, -1], cols[:, -1].conj()))
    return dict(
        manifest_sha256=old["manifest_sha256"],
        scope="Single C12 contrast on the CD-bright calibration family at p=1/3.",
        sites=old["sites"],
        bright_CD=eig[2:].tolist(),
        bright_C=val[2:].tolist(),
        squared_overlap=overlaps,
        common_launch=[v.real.tolist(), v.imag.tolist()],
        calibrated=ref,
        highest_phase_flipped=flipped,
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2, allow_nan=False))
