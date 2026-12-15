"""Measure the linearized angular scalar with a single two-arm setting."""

from functools import cache
from pathlib import Path
import json
import numpy as np
from . import angular_sign as z
from . import exchange_form as e

OUT = Path(__file__).with_suffix(".json")


@cache
def operators():
    initial, delta = e.group(12, "CD")
    k = initial + z.a.REF * delta
    g, _, _ = z.certificate()
    split = z.projections(k)
    diag, off = split(g)
    d = (diag + off).expand()
    # On the three-dimensional support a commutator with a rank-one
    # operator has zero determinant. Trace of its cube tests this exactly.
    for op in (d, delta):
        comm = (k @ op - op @ k).expand()
        cube = z.trace((comm @ comm).expand() @ comm)
        assert cube.as_real_imag()[0].expand() == 0
        assert z.a.sign(cube.as_real_imag()[1])
    return tuple(np.array(x, complex) for x in (k, delta, d))


def launch():
    k, _, d = operators()
    support = np.linalg.eigh(k)[1][:, -3:]
    w, basis = np.linalg.eigh(support.conj().T @ d @ support)
    v = support @ basis
    for col in v.T:
        c = col[np.argmax(abs(col))]
        col *= c.conjugate() / abs(c)
    low = np.sqrt((w[1] - w[0]) / (w[2] - w[0])) * v[:, 0]
    high = np.sqrt((w[2] - w[1]) / (w[2] - w[0])) * v[:, 2]
    return high + low, high - low, w


def read(a, b):
    """Return all nine signed means at each source setting, including misses."""
    balanced = np.r_[a, b] / np.sqrt(2)
    start = np.einsum("xai,a->xi", e.f.arms(), balanced)
    final = e.r.step(start, 1, 12)
    signs = np.stack([e.r.read(final[:, None, :], i)[0] for i in range(9)])
    return np.stack([(signs * e.r.operator(p)).sum(axis=(1, 2)) for p in e.f.DIALS])


def estimate(cd, w):
    change = (cd[-1] - cd[0]) / (e.f.DIALS[-1] - e.f.DIALS[0])
    return (w[2] - w[0]) * change - w[1] * 33 / 256


def report():
    k, h, d = operators()
    a, b, w = launch()
    signs = read(a, b)
    cd = signs[:, 2:4].sum(axis=1)
    rest = signs[:, [0, 1, 4, 5, 6, 7, 8]].sum(axis=1)
    overlap = np.vdot(b, a).real
    assert np.max(abs(cd + rest - overlap)) < 1e-14
    assert abs(estimate(cd, w) - np.trace(d @ h)) < 1e-13
    assert abs(np.vdot(b, k @ a).real - cd[1]) < 1e-14
    return dict(
        manifest_sha256=e.r.m.reg.DIGEST,
        scope="Single prepared polarization pair. The model supplies the trace of the response.",
        sites=e.r.m.SUPPORT,
        signal=np.stack((a.real, a.imag)).tolist(),
        reference=np.stack((b.real, b.imag)).tolist(),
        weights=w.tolist(),
        GH_odd=e.f.DIALS,
        signed_means_ABCDEFGHI=signs.tolist(),
        cd=cd.tolist(),
        complement=rest.tolist(),
        slope_cd=float(estimate(cd, w)),
        slope_complement=float(estimate(overlap - rest, w)),
        absolute_error_multiplier=float(6 * (w[2] - w[0])),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
