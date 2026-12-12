"""Recover the scale and exclusive overlap using only signed comparisons."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, polar

HERE = Path(__file__).resolve().parent
Q = np.array([[1, 1], [-1, 1], [0, -2]]) / np.sqrt([2, 6])
PAULI = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
D = 26
TRI = np.triu_indices(D)
ERR_PRODUCT = 1e-9
ERR_SCALE = 1e-7
ERR_NUM = 1e-5


def require(ok, why):
    if not ok:
        raise ValueError(why)


def calibrate(differences):
    a, b = np.vectorize(lambda s: float(Fraction(s)))(differences)
    K, J = -a[:, :D], -b[:, :D] / 2
    require(
        K.shape == J.shape == (D, D)
        and np.array_equal(K, K.T)
        and np.array_equal(J, J.T),
        "response",
    )
    c, V = eigh(J, K)
    require(
        c[0] >= 0.5 - 1e-12 and c[-1] < 1 and np.min(np.diff(c)) > 1e-6,
        "unresolved lines",
    )
    phi = np.arccos(c)
    sin = np.sin(phi)
    W = np.sqrt(2 * sin[:, None]) * V.T
    x, y = W @ a[:, D:], W @ b[:, D:]
    d = (x + 1j * (y - c[:, None] * x) / sin[:, None]) / 2
    U, P = polar(d @ Q)
    require(np.linalg.eigvalsh(P)[0] > 1e-4, "missing pulse")
    return phi, W, U


def demix(phi):
    i, j = np.triu_indices(D, 1)
    high, low = phi[i] + phi[j], phi[i] - phi[j]

    def harmonic(freq):
        return np.exp(-1j * np.arange(4)[:, None] * freq[:, None, :])

    off = harmonic(np.stack([low, -low, high, -high], axis=1))
    diag = harmonic(np.stack([phi * 0, 2 * phi, -2 * phi], axis=1))
    diag[:, :, 0] = 2
    weights = np.zeros((D, D, 4), complex)
    weights[i, j] = np.linalg.inv(off)[:, 0]
    weights[j, i] = weights[i, j].conj()
    weights[np.arange(D), np.arange(D)] = np.linalg.pinv(diag)[:, 0]
    return weights, min(np.min(np.linalg.svd(a, compute_uv=False)) for a in (off, diag))


def dual(W, weights, U):
    """Linear weights on the upper triangle of each real Stokes product matrix."""
    trace = np.eye(D)[:, :, None, None] * np.eye(2)
    selected = (U.conj() @ U.T)[:, :, None, None] * np.eye(2)
    target = np.einsum("ir,js->ijrs", U.conj(), U)
    coeff = np.einsum("aijrs,brs->aijb", [trace, selected, target], PAULI / 2)
    both = np.einsum("ijk,aijb,it,ju->aktub", weights, coeff, W, W, optimize=True).real
    t, u = TRI
    return both[:, :, t, u] + both[:, :, u, t] * (t != u)[:, None]


def infer(dual, products):
    require(
        products.shape == (4, len(TRI[0]), 4) and np.all(np.isfinite(products)),
        "products",
    )
    centre = np.einsum("akpb,kpb->a", dual, products)
    amp = np.sum(abs(dual), axis=(1, 2, 3))
    return centre, ERR_PRODUCT * amp + ERR_NUM, amp


def positive_interval(c, e):
    N, S, T = c
    n, s, t = e
    require(N + n > S - s and T - S > s + t, "insufficient contrast")
    return max(13 / (N + n), 12 / (N + n - S + s)), 0.5 / (T - S - t - s)


def select(blank, bounds):
    x, y = 2 * blank - 1
    require(abs(math.hypot(x, y) - 1) < 1e-6, "bridge visibility")
    theta = math.atan2(y, x) / 4.5
    lo, hi = bounds
    period = 2 * math.pi / 4.5
    a = math.ceil((lo - theta - ERR_SCALE) / period)
    b = math.floor((hi - theta + ERR_SCALE) / period)
    require(a == b, "no unique phase branch")
    return theta + a * period


def estimate(c, e, scale):
    N, S, T = c * scale - [13, 1, 0.5]
    n, s, t = (scale + ERR_SCALE) * e + ERR_SCALE * abs(c)
    lower = 2 * (T - t) - 2 * (S + s) - N - n
    upper = (T + t) / 2
    require(
        lower <= min(1, upper) and upper >= 0 and min(N + n, S + s) >= 0,
        "unphysical estimate",
    )
    return dict(
        N=round(N, 7),
        S=round(S, 7),
        T=round(T, 7),
        errors=[math.ceil(v * 1e7 + 1) / 1e7 for v in (n, s, t)],
        lower=max(0, math.floor(lower * 1e6) / 1e6),
        upper=min(1, math.ceil(upper * 1e6) / 1e6),
    )


def run(r):
    phi, W, U = calibrate(r["calibration"]["differences"])
    weights, m = demix(phi)
    require(m > 0.006, "cannot separate frequencies")
    taps = {
        (n, v): dual(W, weights, np.exp(-1j * phi[:, None] * n * v) * U)
        for n in (0, 150, 1024)
        for v in ([1] if n == 0 else [1, 0, -1])
    }
    amp = np.max([np.sum(abs(t), axis=(1, 2, 3)) for t in taps.values()], axis=0)
    out = dict(
        phase=[round(min(phi), 8), round(max(phi), 8)],
        singular=round(m, 8),
        amplification=np.ceil(amp).astype(int).tolist(),
        product_error=ERR_PRODUCT,
        scale_error=ERR_SCALE,
        evaluation_error=ERR_NUM,
        banks={},
    )
    for name, bank in r["banks"].items():
        data = bank["moments"]

        def read(kind, n, v):
            return infer(taps[n, v], np.array(data[kind][str(n)]) / r["unit"])[:2]

        bounds = positive_interval(*read("corrected", 0, 1))
        scale = select(np.asarray(bank["blank"]) / r["unit"], bounds)
        rows = []
        for kind, settings in data.items():
            for k in settings:
                n = int(k)
                for v, label in ((1, "forward"), (0, "fixed"), (-1, "reverse")):
                    if v != 1 and (n == 0 or kind != "corrected"):
                        continue
                    extras = {}
                    if v == 1 and kind == "corrected":
                        c, e = read(kind, n, v)
                        u = c[0] + e[0]
                        d = c[2] - c[1] - e[1] - e[2]
                        require(0 < 2 * d <= u, "scale-free contrast")
                        extras["without_bridge"] = (
                            math.floor((15 - u / (2 * d)) * 1e6) / 1e6
                        )
                    rows.append(
                        dict(
                            **extras,
                            input=kind,
                            start=n,
                            packet=label,
                            **estimate(*read(kind, n, v), scale),
                        )
                    )
        out["banks"][name] = dict(
            positive=[
                math.floor(bounds[0] * 1e7) / 1e7,
                math.ceil(bounds[1] * 1e7) / 1e7,
            ],
            scale=round(scale, 10),
            records=rows,
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = run(json.loads((HERE / "readings.json").read_text()))
    target = HERE / "result.json"
    if p.parse_args().write:
        with target.open("x") as handle:
            handle.write(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(target.read_text()), "result mismatch")
    print(data["banks"]["registered"])
