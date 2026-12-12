"""Rational certificate for two nested measured Gaussian algebras."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.experiments.loop_caps import (
    charge as cal,
)

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "boost_overlap/returns.json"
D = 10**17
LIMIT = F(9, 10)


def upward(x, den=10**12):
    return F(-(-x * den // 1), den)


def rounded(mul, den):
    return (mul * D + den // 2) // den


def data():
    raw = SOURCE.read_bytes()
    ref = json.loads((Path(cal.__file__).parent / "readings.json").read_bytes())
    digest = sha256(json.dumps(json.loads(raw)).encode()).hexdigest()
    assert (
        digest
        == ref["digest"]
        == "d237218344192843d211d71486eb4328d77cc662d17fd7e4323a41adec6c7d45"
    )
    assert ref["caps"][0]["faces"] == 16 and ref["caps"][1]["faces"] == 31
    assert F(ref["cap_entry_error"]) == cal.TOL
    manifest = HERE.parents[2] / "runs/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == ref["manifest_sha256"]
    run = next(i for i in json.loads(manifest.read_bytes())["runs"] if i["level"] == 4)
    assert (
        sha256((manifest.parent / run["archive"]).read_bytes()).hexdigest()
        == ref["archive_sha256"]
    )
    assert ref["seed"] == run["seed"]
    assert ref["labels"][:6] == [0, 1, 2, 153, 289, 425]
    return ref, [np.array(v, dtype=object) for v in json.loads(raw)]


def matrices(X, P, n):
    X, P = X[:n, :n], P[:n, :n]
    w, z, lam = cal.propose(X, P)
    unit = cal.UNIT
    _, e = cal.certify(X, P, (w, z, lam))
    g, upper = zip(*(cal.integral(t) for t in lam), strict=True)
    eye = np.eye(n, dtype=object)
    nz = cal.norm(z, unit)
    inv_err = (
        cal.norm(P @ z - eye * (cal.GRID * unit), cal.GRID * unit) + n * cal.TOL * nz
    )
    ez = nz * inv_err / (1 - inv_err)

    # Nominal resolvent integrals with and without the t^2 factor.
    def build(weights):
        vals = np.array([int(v * unit) for v in weights], dtype=object)
        return rounded((w * vals) @ w.T, unit**3)

    G = build(g)
    R = build([(u - 1) * unit / t for u, t in zip(g, lam, strict=True)])
    err = max((a - b) * unit / t for a, b, t in zip(upper, g, lam, strict=True)) + F(
        1, unit
    )
    digit = F(n, 2 * D) + cal.norm(w, unit) * cal.norm(w.T, unit) * err
    assert np.array_equal(G, G.T) and np.array_equal(z, z.T)

    def energy_error(matrix):
        return (digit + e * cal.norm(matrix, D)) / (1 - e)

    eg = energy_error(G)
    er = energy_error(R)
    H = rounded(z * (4 * unit * D) + z @ R @ z, 4 * unit**2 * D)
    eh = (
        ez
        + F(n, 2 * D)
        + ((nz + ez) ** 2 * er + ez * (2 * nz + ez) * cal.norm(R, D)) / 4
    )
    return [(G, upward(eg)), (H, upward(eh))]


def positive(a):
    # Bareiss leading principal minors with exact integer divisions.
    assert np.array_equal(a, a.T)
    a = a.copy()
    last = 1
    for i in range(len(a)):
        pivot = a[i, i]
        assert pivot > 0, (i, pivot)
        block = a[i + 1 :, i + 1 :] * pivot - np.outer(a[i + 1 :, i], a[i, i + 1 :])
        assert not np.any(block % last)
        a[i + 1 :, i + 1 :] = block // last
        last = pivot
    return True


def error(A, B, C):
    prod = upper = 1
    for m, e in (A, B, C):
        t = cal.norm(m, D)
        prod *= t
        upper *= t + e
    return upper - prod


def certify(inner, outer, sector):
    a, x = inner[sector]
    u, _ = inner[1 - sector]
    b, y = outer[sector]
    v, _ = outer[1 - sector]
    n = len(a)
    # Twice the curvature of the modular energy uses only these products after restriction to the inner sources.
    temp = b[:n, :n] @ u @ b[:n, :n] - a @ v[:n, :] @ b[:, :n]
    e = error(outer[sector], inner[1 - sector], outer[sector]) + error(
        inner[sector], outer[1 - sector], outer[sector]
    )
    eye = np.eye(n, dtype=object)
    basis = eye if sector == 0 else eye[:, 1:] - eye[:, 0, None]
    # Units: 10 D³. Require 0.9 B-A > 0 and 36(0.9 B-A)+A'' > 0.
    short = (9 * b[:n, :n] - 10 * a) * D**2
    long = 36 * short + 10 * (temp + temp.T)
    budget = x + LIMIT * y
    for m, eps in [(short, budget), (long, 36 * budget + 2 * e)]:
        allowance = -(-eps * 10 * D**3 // 1)
        assert positive(basis.T @ (m - allowance * eye) @ basis)
    return dict(
        dim=basis.shape[1],
        inner_error=str(x),
        outer_error=str(y),
        second_error=str(upward(2 * e)),
        below_nine_tenths=True,
    )


def run():
    ref, blocks = data()
    a, b = [matrices(*blocks, n) for n in (16, 31)]
    pole = {}
    for label, matrix, index in [("inner", a, 0), ("outer", b, 1)]:
        value = F(matrix[0][0][0, 0], 4 * D)
        err = matrix[0][1] / 4
        lo, hi = map(lambda x: F(str(x)), ref["caps"][index]["bounds"]["pole"])
        assert max(lo, value - err) <= min(hi, value + err)
        pole[label] = float(value)
    return dict(
        pole_check=pole,
        release=ref["release"],
        manifest_sha256=ref["manifest_sha256"],
        archive_sha256=ref["archive_sha256"],
        covariance_digest=ref["digest"],
        labels=ref["labels"][:31],
        potential=certify(a, b, 0),
        flux=certify(a, b, 1),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
