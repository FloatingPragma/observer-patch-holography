"""Return spectra, a finite variational reduction, and inequivalent continuations."""

from hashlib import sha256
from pathlib import Path
from fractions import Fraction
import json

import numpy as np

from ...research.free_records.box import cli
from ...research.tie_code.study import source
from . import escape

SCALE = 10**10
BLOCK = 6


def moments(record):
    return [np.eye(BLOCK, dtype=complex)] + [
        escape.decode(x["return_block"])
        for x in record["release"]
        if "return_block" in x
    ]


def gram(a):
    return np.block(
        [
            [a[j - i] if j >= i else a[i - j].conj().T for j in range(len(a))]
            for i in range(len(a))
        ]
    )


def rounded(x):
    return np.rint(SCALE * x).astype(np.int64).astype(object)


def certify(x):
    # Observer returns in a calibrated phase convention, rounded to 10^-10.
    # Integer positivity tests use an approximate square root only as a witness.
    real, imag = rounded(x.real), rounded(x.imag)
    assert (
        real.shape == (36, 36)
        and np.array_equal(real, real.T)
        and np.array_equal(imag, -imag.T)
    )
    assert all(type(n) is int for a in (real, imag) for n in a.flat)
    eye = np.eye(len(x), dtype=object)
    for sign, bound in [(1, 660), (-1, 1335)]:
        a = sign * (real - eye * (SCALE // 1000) * bound)
        b = sign * imag
        base = (np.array(a, float) + 1j * np.array(b, float)) / SCALE
        root = np.linalg.cholesky(base - 0.001 * np.eye(len(x)))
        u, v = rounded(root.real), rounded(root.imag)
        c = SCALE * (a - eye * (SCALE // 1000)) - (u @ u.T + v @ v.T)
        d = SCALE * b - (v @ u.T - u @ v.T)
        # Frobenius error smaller than .001, proving strict positivity.
        if sum(t * t for r in (c, d) for t in r.flat) * 10**6 >= SCALE**4:
            raise ValueError("Insufficient precision for the Gram certificate")
    # 30 uncertain complex entries per row, at most 2*sqrt(2)*eps per entry.
    assert 30 * 3 * Fraction(1, 10**5) < Fraction(1, 1000)

    # cos(t) >= 1-t²/2+t⁴/24-t⁶/720 at t in [0,5/4].
    def lower(t):
        return 1 - t**2 / 2 + t**4 / 24 - t**6 / 720

    width = 2 * sum(lower(Fraction(n, 4)) for n in (1, 3, 5))
    assert 6 * Fraction(1336, 1000) / width**2 < Fraction(494, 1000)
    assert 6 * Fraction(1336, 1000) / Fraction(59125, 10000) ** 2 < Fraction(23, 100)


def completions(a):
    # Shift columns by one block on the first 30-dimensional subspace.
    q = np.linalg.cholesky(gram(a)).conj().T
    source, target = q[:, :-BLOCK], q[:, BLOCK:]
    partial = target @ np.linalg.pinv(source)

    def orthogonal(t):
        return np.linalg.qr(t, mode="complete")[0][:, -BLOCK:]

    domain = orthogonal(source)
    image = orthogonal(target)
    v = q[:, :BLOCK]
    # Make the maximum separation occur on the same declared input column.
    # This avoids relying on the library choice of null-space basis.
    e = v[:, 0]
    x = domain.conj().T @ q[:, -BLOCK]
    y = image.conj().T @ e
    difference = 2 * np.linalg.norm(x) * np.linalg.norm(y)

    def frame(z):
        result = np.linalg.qr(z[:, None], mode="complete")[0]
        result[:, 0] = z / np.linalg.norm(z)
        return result

    fill = image @ frame(y) @ frame(x).conj().T @ domain.conj().T
    return v, [partial + fill, partial - fill], difference


def read(mounted=False):
    raw = Path(escape.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    assert source(mounted)[0]["manifest_sha256"] == record["manifest"]
    a = moments(record)
    cert = gram(a)
    certify(cert)
    v, gates, diff = completions(a)
    phases = []
    for gate in gates:
        np.testing.assert_allclose(gate.conj().T @ gate, np.eye(36), rtol=0, atol=5e-14)
        z = v
        for block in a:
            np.testing.assert_allclose(v.conj().T @ z, block, rtol=0, atol=5e-14)
            z = gate @ z
        signal = np.vdot(v[:, 0], z[:, 0])
        phases.append(float((1 + signal.real) / 2))
    assert abs(phases[0] - phases[1] - diff / 2) < 1e-13 and diff > 1.9
    held_out = escape.run(False, "release", (24,))[0]
    actual = escape.decode(held_out["return_block"])
    p = float((1 + actual[0, 0].real) / 2)
    assert 0.45 < p < 0.55
    return dict(
        first_column_registered_at_24=p,
        half_radian_weight_upper=0.494,
        manifest=record["manifest"],
        input_sha256=sha256(raw).hexdigest(),
        clock_counts=[0, 4, 8, 12, 16, 20],
        dimension=len(cert),
        rounding=SCALE,
        raw_extremes=np.linalg.eigvalsh(cert)[[0, -1]].tolist(),
        error_per_probability=1e-5,
        lower=0.659,
        upper=1.336,
        upper_single_line=1.336 / 6,
        half_width=0.1,
        arc_weight_upper=0.23,
        first_column_plus_at_24=phases,
    )


if __name__ == "__main__":
    cli(read, __file__)
