"""Certify two successive exterior electric comparisons on the exact Level 1 chart."""

from fractions import Fraction
import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from .patch import PATCH
from .reach import matrices
from .remote import SCALE

UNIT = 10**10


def panels(chart, k):
    axes = [chart.index[pair] for pair in PATCH]
    first = np.any(k[:, axes] != 0, axis=1)
    second = first | np.any(k[:, first] != 0, axis=1)
    return ~first, ~second


def fixed(m):
    return np.rint(m * UNIT).astype(np.int64).astype(object)


def candidates(k, one, two):
    # Floating point only proposes matrices for the integer certificate.
    a, b = np.linalg.eigh(k)
    u = b[:, a > 0.125]
    a = a[a > 0.125]
    assert len(a) == 26
    nu = np.sqrt(a - a**2 / 4)
    fourth = fixed((u * np.sqrt(nu)) @ u.T)
    rows = np.vstack((u[one], u[two] * (1 - a / 2 - 1j * nu)))
    inverse = u @ np.linalg.pinv(rows)
    return fourth, fixed(inverse.real), fixed(inverse.imag)


def square(m):
    return sum(x * x for x in m.flat)


def certify(k, one, two, fourth, br, bi):
    """Inputs are integer numerators. No approximate rank is used."""
    assert k.dtype == object and np.array_equal(k, k.T)
    for m in (fourth, br, bi):
        assert m.dtype == object and all(type(t) is int for t in m.flat)
    # L=H^T H / UNIT^2 >= 0. Bound ||L^2-G||_F by 10^-7.
    ell = fourth.T @ fourth
    g = 4 * SCALE * k - k @ k
    error = 4 * SCALE**2 * (ell @ ell) - UNIT**4 * g
    assert square(error) * 10**14 < (4 * SCALE**2 * UNIT**4) ** 2
    # W0 K as real and imaginary integer blocks with common denominator den.
    den = 2 * SCALE**2 * UNIT**2
    re = np.vstack((k[one] * (2 * SCALE), (2 * SCALE * k - k @ k)[two])) * UNIT**2
    im = np.vstack((np.zeros_like(k[one]), -2 * SCALE * (ell @ k)[two]))
    assert square(br) + square(bi) < (330 * UNIT) ** 2
    # (I-B W0) K
    residual = k * (den // SCALE * UNIT) - (br @ re - bi @ im)
    skew = br @ im + bi @ re
    assert square(residual) + square(skew) < (den * UNIT) ** 2 // 10**12
    # ||y|| <= 330 ||W y|| + (8e-6+330*3e-7)||y||
    assert Fraction(330 * 3, 10**7) + Fraction(8, 10**6) < Fraction(1, 1000)
    assert Fraction(999, 1000) / 330 > Fraction(3, 1000)


def read(mounted=False):
    info = check_chart(mounted)
    chart, _, k, _ = matrices()
    raw = (SCALE * k).tolist()
    assert all(x.is_Integer for row in raw for x in row)
    numer = np.array([[int(x) for x in row] for row in raw], dtype=object)
    one, two = panels(chart, numer)
    assert (one.sum(), two.sum()) == (82, 41)
    certify(numer, one, two, *candidates(np.array(k, float), one, two))
    assert 27**2 * Fraction(1, 8) > 9**2
    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        contacts=list(map(list, PATCH)),
        checks=[int(one.sum()), int(two.sum())],
        exterior=[
            [list(e) for i, e in enumerate(chart.seams) if mask[i]]
            for mask in (one, two)
        ],
        certificate=dict(
            rounding_denominator=UNIT,
            square_residual_max=1e-7,
            reconstruction_residual_max=1e-6,
            inverse_norm_max=330,
            minimum_gain=0.003,
            variance_sum_per_quantum_min=0.000162,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
