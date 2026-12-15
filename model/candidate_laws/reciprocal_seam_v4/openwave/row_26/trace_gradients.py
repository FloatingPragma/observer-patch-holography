"""Test the missing four trace gradients on signed scalar profiles, for an action family."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import harmonic_stress as h

OUT = Path(__file__).with_suffix(".json")
DIRECTIONS = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, 0, 1]])
SIGNS = np.array([1, -1])


def pulse(direction, mesh, contact):
    """One linear and one corrected quadratic pulse, combined before squaring."""
    nu, weights = h.sky()
    cosine = nu @ direction
    linear = 1 - 3 * cosine
    quadratic = 1 + 3 * cosine + 2.5 * (3 * cosine**2 - 1)
    steps = np.arange(-4, 5)
    taps = -np.sign(steps) * contact[abs(steps)] * mesh / 2

    def read(point):
        y = point - h.CENTRE
        delay = y[0] - nu @ y[1:]
        if np.max(abs(np.rint(mesh * delay) - mesh * delay)) > 1e-10:
            raise ValueError("off sweep grid")
        z = delay[:, None] + steps / mesh
        if np.max(abs(z)) > 0.25:
            raise ValueError("outside drive")
        a = (weights * linear) @ ((z**2 / 2) @ taps)
        square = (weights * quadratic) @ ((z**3 / 3 - z / (3 * mesh**2)) @ taps)
        return (a + SIGNS * square) / 2

    return read


def gradients(star, read):
    """Coordinate derivatives of the conformal stress and the change per unit lambda.

    At O the profiles vanish with equal first derivatives. The kinetic
    contrast and U through second order vanish there, removing all terms
    with connection or gain derivatives. Work with lower tensor indices.
    """
    psi, d, dd = h.derivatives(read)
    if max(abs(psi).max(), abs(d @ SIGNS).max()) > 1e-10:
        raise ValueError("requires matched first derivatives through a common node")
    q = star**2 * np.einsum("ija,ka,a->ijk", dd, d, SIGNS)
    kinetic = q + q.swapaxes(1, 2)
    third = 2 * (kinetic + q.transpose(2, 0, 1))

    def metric_trace(t):
        return np.einsum("iab,ab,jk->ijk", t, h.ETA, h.ETA)

    extra = metric_trace(third) - third
    return kinetic - metric_trace(kinetic) / 2 + extra / 6, extra


def panel(k, contact, mesh):
    star = k @ h.CENTRE
    readers = [pulse(direction, mesh, contact) for direction in DIRECTIONS]
    centers = np.array([h.sources(k, read)[3:] for read in readers])
    conf, extra = np.stack([gradients(star, read) for read in readers], axis=1)
    trace = star**2 * np.einsum("niab,ab->ni", extra, h.ETA)
    return dict(
        central_stress_max=float(abs(centers).max()),
        divergence_max=float(
            star**2
            * abs(np.einsum("sniab,ia->snb", np.stack([conf, extra]), h.ETA)).max()
        ),
        trace_gradient_lambda_zero_max=float(
            star**2 * abs(np.einsum("niab,ab->ni", conf, h.ETA)).max()
        ),
        trace_gradient_per_lambda=trace.tolist(),
        minimal_mass2_smallest_singular=float(
            np.linalg.svd(trace / 6, compute_uv=False)[-1]
        ),
    )


def report():
    raw = h.OUT.read_bytes()
    ref = json.loads(raw)
    if ref["manifest_sha256"] != sha256(h.t.pair.MANIFEST.read_bytes()).hexdigest():
        raise ValueError("wrong release")
    k = np.array(ref["gain_coefficients"])
    contact = 2 * h.t.guide.ordered(h.t.guide.tapes(4)).imag
    frozen = 2 * h.t.guide.ordered(h.t.guide.tapes(4, 0)).imag
    return dict(
        group=ref["group"],
        manifest_sha256=ref["manifest_sha256"],
        calibration_sha256=sha256(raw).hexdigest(),
        A_star=float(k @ h.CENTRE),
        directions=DIRECTIONS.tolist(),
        scope="Calibrated profiles on fixed de Sitter. Stress and trace gradients depend on the supplied action.",
        grids={str(n): panel(k, contact, n) for n in (160, 320)},
        frozen=panel(k, frozen, 160),
        measured_lambda=None,
        measured_metric_response=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
