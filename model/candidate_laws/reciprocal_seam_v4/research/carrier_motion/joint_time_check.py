"""Independent Fourier and Cholesky check of the three measured clock ratios."""

import json
from math import log, pi

import numpy as np
from scipy.linalg import cholesky, eigh, solve_triangular, toeplitz
from scipy.optimize import brentq

from ...openwave.row_28 import guide_current as theory
from . import joint_time as joint
from .registration import digest


def remote(count):
    # At momentum theta on the two-site cells the sweep has determinant
    # -1 and trace -i(1-cos theta). The pilots use angular weights 1 and
    # 1-cos theta. The displaced taps lie two cells away.
    n = 2048
    assert count + 3 < 2 * n
    c = np.cos(pi * (np.arange(n) + 0.5) / n)
    shift = 2 * c * c - 1
    u = np.ones(n, complex)
    v = (1 - 1j + (1 + 1j) * c) / 2
    result = []
    for _ in range(count):
        wave = u * shift
        result.append(np.mean(wave) * np.mean(wave * (1 - c)))
        u, v = v, u - 1j * (1 - c) * v
    return np.array(result)


def compare(remote_lag, n):
    q = theory.theory(n - 1)
    L = cholesky(toeplitz(q.real), lower=True)
    D = toeplitz(q).imag
    M = solve_triangular(L, D, lower=True)
    M = solve_triangular(L, M.T, lower=True).T
    lam, U = eigh(1j * M, driver="evr")
    phase = -2 * np.arctanh(lam)
    # The receiver row is a convolution. Fold it with the inverse
    # whitening map before evaluating either of the two moved signals.
    x = (np.arange(n) + 0.5) / n
    y = (np.arange(-n // 5, n + n // 5) + 0.5) / n
    side = n * 6 // 5
    lag = remote_lag[1:side].imag
    kernel = np.r_[-lag[::-1], 0, lag]
    z = np.clip(y, 0, 1)
    w = np.clip((y - 1.15) * 20, 0, 1)
    window = 1 - w**3 * (10 - 15 * w + 6 * w**2)

    def coeff(mark, test):
        weighted = np.correlate(kernel, mark * window, "valid")[::-1]
        row = solve_triangular(L, weighted, lower=True) @ U
        return row * (U.conj().T @ (L.T @ test))

    a = coeff(z * (1 - z / 2), x**2 * (1 - x))
    b = coeff(z * z / 2, x * (1 - x) ** 2)

    def ratio(s):
        h = np.exp(1j * s * phase)
        return float((b @ h).real / (a @ h).real)

    zero = ratio(0)

    def root(target):
        return brentq(lambda s: ratio(s) / zero - target, 0, 0.296)

    return root


def make(n=2560):
    path = joint.cc.HERE / "joint_time.json"
    reg = json.loads(path.read_bytes())
    assert digest(joint.LONG) == reg["input_sha256"][joint.LONG.name]
    measurements = joint.long_data()
    response = remote(len(measurements["AA"][0]))
    errors = {s: float(abs(response - measurements[s][0]).max()) for s in ("AB", "BA")}
    errors["AA"] = float(
        abs(theory.theory(len(response) - 1) - measurements["AA"][0]).max()
    )
    assert max(errors.values()) < 2e-14
    root = compare(response, n)
    fields = {}
    for f, v in reg["panels"].items():
        checks = v["compared"][str(n)]
        local = [root(c["word_ratio"]) for c in checks["readings"]]
        for r, c in zip(local, checks["readings"], strict=True):
            a, b = c["continuous"]
            assert a < r < b
        t = v["scan"]["1000"]
        h = t["rate"]["global_h"]
        g = v["trigger"]
        times = [log(g[i] / g[j]) / h for i, j in zip(*joint.PAIRS, strict=True)]
        ratio = [s / u for s, u in zip(times, local, strict=True)]
        residue = local[0] + local[1] - local[2]
        fields[f] = {
            "parameters": local,
            "durations": times,
            "conversion": ratio,
            "nonadditivity": residue,
        }
    return {
        "manifest_sha256": reg["manifest_sha256"],
        "input_sha256": digest(path),
        "samples": n,
        "maximum_sign_product_errors": errors,
        "fields": fields,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
