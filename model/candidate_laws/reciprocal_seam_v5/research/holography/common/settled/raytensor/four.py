"""Four through-centre profiles from v5 activation counts and seven omitted cuts."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from itertools import combinations_with_replacement as monomials
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, diff, symbols

from . import experiment, panel

HERE = Path(__file__).parent
FIT = (0, 1, 3, 5)
HELD = (2, 4, 6, 7, 8, 9, 10)
TAIL = 30
S3 = tuple(monomials(range(3), 2))
S4 = tuple(monomials(range(4), 2))
V, W, _ = panel.design()


def embedding(normal):
    gamma = normal[0]
    w = np.array(normal[1:], dtype=object)
    return np.vstack([w, np.eye(3, dtype=object) + np.outer(w, w) / (1 + gamma)])


def restriction(normal, degree):
    """Pull back homogeneous monomials in Y to Y=L v over the rationals."""
    ind = {m: k for k, m in enumerate(monomials(range(3), degree))}
    cols = list(monomials(range(4), degree))
    a = np.full((len(ind), len(cols)), F(0))
    l = embedding(normal)
    for k, col in enumerate(cols):
        for z in product(range(3), repeat=degree):
            a[ind[tuple(sorted(z))], k] += np.prod(
                [l[i, j] for i, j in zip(col, z, strict=True)]
            )
    return a


def design(settings):
    mats = []
    for f in settings:
        # The matrix coefficients are half the off-diagonal monomial coefficients.
        a = restriction(f.normal, 2)
        for i, (j, k) in enumerate(S3):
            for t, (p, q) in enumerate(S4):
                a[i, t] *= F(1 + (p != q), 1 + (j != k))
        mats.append(a)
    fit = np.vstack([mats[i] for i in FIT])
    decoder = panel.interval.inverse(fit.T @ fit) @ fit.T
    assert np.array_equal(decoder @ fit, np.eye(10))
    cubic = [restriction(settings[i].normal, 3) for i in FIT]
    ranks = [
        [Matrix(fit[: 6 * j]).rank(), Matrix(np.vstack(cubic[:j])).rank()]
        for j in range(1, 5)
    ]
    assert ranks == [[6, 10], [9, 16], [10, 19], [10, 20]]
    return np.array(mats, float), np.array(decoder, float), ranks


def quintic(settings):
    """A regular extension invisible on all four input hyperplanes."""
    t, x, y, z = symbols("t x y z")
    v = Matrix(symbols("v0 v1 v2"))
    q = t * (5 * t - 3 * x) * (5 * t - 3 * y) * (5 * t - 3 * z) / 64

    def pull(j):
        return q.subs(
            dict(
                zip(
                    (t, x, y, z), Matrix(embedding(settings[j].normal)) * v, strict=True
                )
            )
        ).expand()

    assert all(pull(j) == 0 for j in FIT)

    def lap(poly):
        return sum(diff(poly, coord, 2) for coord in v)

    def point(poly):
        return poly.subs(dict(zip(v, [Rational(1, 2), Rational(1, 2), 0], strict=True)))

    held = pull(10)
    r1 = point(lap(lap(held))) / 384
    r3 = (point(lap(held)) - 32 * r1) / 20
    r5 = point(held) - r1 - r3
    reading = -(24 * r3 + (64 - Rational(640, 7) / 64) * r5) / 4
    assert reading == Rational(126705, 1075648)
    return F(reading)


def coefficients():
    # Even signed activation profile F(v) = tr(B)/6 - v' B v.
    z = np.sum(V**2, axis=1)
    even = np.array(
        [W * (8 * (i == j) * (1 - z) - 24 * V[:, i] * V[:, j]) for i, j in S3]
    )
    odd = 6 * V.T * W
    return even, odd


def evals(v):
    return np.stack(
        [(i == j) / 6 - (1 + (i != j)) * v[:, i] * v[:, j] for i, j in S3], axis=1
    )


def activation(records, settings):
    y, variances, maxima = [], [], []
    for j, (row, f) in enumerate(zip(records, settings, strict=True)):
        assert row["normal"] == list(map(str, f.normal)) and F(row["gain"]) == f.gain
        n = row["trials_per_cell"]
        bank = np.array(row["spatial" if j in FIT else "second_bank"])
        assert bank.shape == (57, 7) and (bank.sum(axis=1) == n).all()
        d, gamma = float(f.gain), float(f.normal[0])
        signed = bank[:, 0] - bank[:, 1] + bank[:, 3] - bank[:, 4]
        y.append(18 * signed / (n * d * d))
        lim = min(1, d * (gamma + sqrt(gamma**2 - 1)))
        variances.append((18 * lim / d**2) ** 2 / n)
        maxima.append(36 / (d * d * n))
    return np.array(y), np.array(variances), np.array(maxima)


def contrast(reader, bank):
    """Bernstein on each linear functional, combining weights of reused cells first."""
    y, var, high = bank
    values = np.einsum("kij,ij->k", reader, y)
    variance = np.einsum("kij,i->k", reader**2, var)
    cap = (abs(reader) * high[None, :, None]).max(axis=(1, 2))
    width = np.sqrt(2 * TAIL * variance) + 2 * TAIL * cap / 3
    return np.stack([values, width], axis=1)


def compare(data, settings, mats, decoder, extra):
    bank = activation(data["frames"], settings)
    even, odd = coefficients()
    local = np.eye(len(settings))[:, :, None]
    direct = local[:, None, :, :] * even[None, :, None, :]
    reconstruct = np.einsum(
        "dt,tij->dij", decoder, direct[list(FIT)].reshape(24, 11, 57)
    )
    b = contrast(reconstruct, bank)
    eta = np.array([(-1 if i == 0 else 1) * (i == j) for i, j in S4])
    metric_trace = np.einsum("k,kij->ij", eta, reconstruct)
    centre = contrast(reconstruct - eta[:, None, None] * metric_trace, bank)
    zeros = {}

    def null(name, coeff):
        measured = contrast(coeff.reshape(-1, 11, 57), bank)
        deviation = float(np.max(abs(measured[:, 0]) / measured[:, 1]))
        assert deviation < 1
        zeros[name] = [len(measured), deviation]

    forecast = np.einsum("ntd,dij->ntij", mats, reconstruct)
    null("fit_residual", (direct - forecast)[list(FIT)])
    null("omitted_profiles", (direct - forecast)[list(HELD)])
    null("odd_dipoles", local[:, None, :, :] * odd[None, :, None, :])
    # Test individual signed activations before either modal projection.
    for j in HELD:
        cell = local[j, None, :, :] * np.eye(57)[:, None, :]
        null(f"cells_{j}", cell - np.einsum("st,tij->sij", evals(V), forecast[j]))

    # Last, reversed XY cut. One actual displaced ball retains the odd noise.
    v = np.array([0.5, 0.5, 0.0])
    loc = np.array([[0.0, 0.0, 0.0], v])
    det = 6 * evals(loc)
    pred = np.einsum("st,tij->sij", det, forecast[10])
    obs = np.einsum("st,tij->sij", det, direct[10])
    obs[1, 10] += 27 / sqrt(1 - 1 / 64) * (v @ odd)
    null("centre_and_ball", pred - obs)
    residual = contrast(obs - pred, bank)[1]
    assert abs(residual[0] - float(extra)) > residual[1]
    wrong = contrast(pred - np.einsum("st,tij->sij", det, direct[7]), bank)
    assert abs(wrong[1, 0]) > wrong[1, 1]
    return {
        "ambient_B": b.tolist(),
        "normal_tensor_at_origin": centre.tolist(),
        "nulls_count_max_fraction": zeros,
        "omitted_reversed_xy_B_forecast": contrast(forecast[10], bank).tolist(),
        "omitted_reversed_xy_B_read": contrast(direct[10], bank).tolist(),
        "centre_ball_forecast": contrast(pred, bank).tolist(),
        "centre_ball_read": contrast(obs, bank).tolist(),
        "wrong_bearing_even_difference": wrong.tolist(),
        "ball_read_minus_forecast": residual.tolist(),
    }


def run():
    source = (HERE / "receipt.json").read_bytes()
    data = json.loads(source)
    reg = panel.sky.registration()
    assert all(data[k] == reg[k] for k in ("manifest", "extract"))
    assert data["pilot_words"] == panel.native()
    settings = panel.settings()
    mats, decoder, ranks = design(settings)
    extra = quintic(settings)
    result = {
        "quintic_ball_shift": str(extra),
        "source_sha256": hashlib.sha256(source).hexdigest(),
        "manifest": data["manifest"],
        "extract": data["extract"],
        "fit": list(FIT),
        "held": list(HELD),
        "ambient_order": list(map(list, S4)),
        "cut_order": list(map(list, S3)),
        "even_odd_ranks": ranks,
        "tail": TAIL,
    }
    for name in ["ray", "mixture"]:
        result[name] = compare(data[name], settings, mats, decoder, extra)
    return experiment.rounded(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    result = run()
    dst = HERE / "four.json"
    if opt.write:
        dst.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(result, json.loads(dst.read_text()))
    for key in ("ray", "mixture"):
        print(key, result[key]["centre_ball_forecast"], result[key]["centre_ball_read"])
