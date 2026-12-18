"""A six-setting chord test with two more settings reserved for consistency.

Everything beyond the equator and the extrapolation to zero filter width
are hypotheses of the decoder. No direct scalar reading is implied.
"""

from pathlib import Path
import json
import numpy as np
from scipy.special import eval_legendre, eval_chebyu
from . import geometry, latitude, neighbours, receive, response, series


def readings(data, x, a, b, first="rate", second="close", slope=True):
    # Group by total degree. This check deliberately tests integer line assignment.
    result = np.zeros(5)
    for channel, order in [(first, 2), (second, 4)]:
        if order == 4 and not slope:
            continue
        weights = np.array([v["power"] for v in data[channel]])
        modes, coupling, _, _ = latitude._table(order)
        amplitudes = weights[modes].prod(axis=1) @ coupling
        for (n, ell), v in zip(latitude.LINES, amplitudes):
            degree = n + order // 2 - 1
            if degree <= 4:
                result[degree] += (
                    v
                    * eval_legendre(ell, x)
                    * latitude._radial(degree, ell, a)
                    * latitude._radial(degree, ell, b)
                )
    return result


def extrapolate(a, dt):
    # Infer a reciprocal quadratic using only orders 0 through 2.
    b = -a[1] / a[0]
    c = b * b - a[2] / a[0]
    error = a[3:] + b * a[2:-1] + c * a[1:-2]
    value = (np.exp(1j * dt) + b + c * np.exp(-1j * dt)) / a[0]
    return value, error


def solve(D):
    ev = np.linalg.eigvalsh(D)
    if min(abs(ev)) < 1e-9 or (ev > 0).sum() != 2 or (ev < 0).sum() != 4:
        return None
    k = 2 * np.linalg.solve(D, np.ones(len(D))).sum()
    return float(k) if k > 0 else None


def audit(D):
    train = D[:6, :6]
    k = solve(train)
    result = dict(
        train_eigen=np.linalg.eigvalsh(train).tolist(),
        curvature=k,
        extra_pair_curvature=solve(D[np.ix_([0, 1, 2, 3, 6, 7], [0, 1, 2, 3, 6, 7])]),
    )
    if k is None:
        return result
    # Any actual cross-column must annihilate the null vector of the training Gram.
    null = np.linalg.solve(train, np.ones(6))
    result["cross_defect"] = (D[6:, :6] @ null - 1).tolist()
    gram = 1 - k * D / 2
    # For six ideal training readings this has rank five. Use all the observed
    # inner products with training settings, no inner product within the held pair.
    pred = gram[6:, :6] @ np.linalg.pinv(gram[:6, :6], rcond=1e-9) @ gram[:6, 6:]
    hold = gram[6:, 6:]
    result.update(
        max_held_norm_error=float(abs(np.diag(pred) - 1).max()),
        predicted_chord=float(2 * (1 - pred[0, 1]) / k),
        held_chord=float(D[6, 7]),
        relative_error=float(abs(2 * (hold[0, 1] - pred[0, 1]) / (k * D[6, 7])))
        if abs(D[6, 7]) > 1e-9
        else None,
        gram_singular=np.linalg.svd(gram, compute_uv=False).tolist(),
    )
    return result


def compare(data, directions, phases, *, positive=False, **settings):
    phase = np.repeat(phases, [4, 2, 2])
    eta = 2 * np.arctan(np.exp(phase))
    psi = np.array([0] * 4 + [np.pi / 2, -np.pi / 2] * 2)
    axes = np.vstack([directions, np.tile(directions[0], (4, 1))])
    x = np.clip(axes @ axes.T, -1, 1)
    D = np.zeros((8, 8))
    residual = []
    imaginary = []
    coeff = np.zeros((8, 8, 5))
    for i, j in zip(*np.triu_indices(8)):
        coeff[i, j] = coeff[j, i] = readings(data, x[i, j], psi[i], psi[j], **settings)
    inner = coeff[:, :, 1]
    norm = np.sqrt(np.diag(inner))
    if positive:
        spectrum = np.linalg.eigvalsh(inner)
        if np.min(spectrum) < -1e-9 or np.count_nonzero(spectrum > 1e-9) != 4:
            raise ValueError("need four positive first-line directions")
    if positive and min(norm) <= 0:
        raise ValueError("missing direction")
    poles = []
    diagonal = []
    deviation = []
    for i, j in zip(*np.triu_indices(8)):
        coef = coeff[i, j]
        if positive:
            # Normalize the measured first-line Gram, then assume the full
            # conformal descendants. Only the higher coefficients can test this.
            X = np.clip(inner[i, j] / (norm[i] * norm[j]), -1, 1)
            law = coef[0] * eval_chebyu(np.arange(5), X)
            deviation.extend(coef[2:] - law[2:])
            value = 2 * (np.cos(eta[i] - eta[j]) - X) / coef[0]
            error = coef[2:] - 2 * X * coef[1:-1] + coef[:-2]
        else:
            b = -coef[1] / coef[0]
            c = b * b - coef[2] / coef[0]
            value, error = extrapolate(coef, eta[i] - eta[j])
            roots = abs(np.roots([c, b, 1]))
            if len(roots):
                poles.append(
                    dict(pair=[int(i), int(j)], minimum_radius=float(min(roots)))
                )
        if i == j:
            diagonal.append(float(value.real))
            continue
        residual.extend(error)
        imaginary.append(value.imag)
        D[i, j] = D[j, i] = value.real
    gain = np.outer(np.sin(eta), np.sin(eta))
    return dict(
        optical=eta.tolist(),
        diagonal_before_zero=diagonal,
        poles_inside=[v for v in poles if v["minimum_radius"] < 1 - 1e-7],
        first_eigenvalues=np.linalg.eigvalsh(inner).tolist(),
        max_descendant_error=float(np.max(np.abs(deviation))) if deviation else None,
        inverse_real=D.tolist(),
        max_imag=float(np.max(np.abs(imaginary))),
        max_recurrence_residual=float(np.max(np.abs(residual))),
        modular_gain=audit(D / gain),
        constant_gain=audit(D),
    )


def run():
    log, tape, h = receive.load("series")
    other = receive.load("series", 15)[2]
    if h["active_sha256"] != other["active_sha256"]:
        raise ValueError("different deliveries")
    data = response.read(log, tape, series.OFFSET)
    hand = neighbours.trips(log, tape)
    # First dispatch, last arrival home, and an intermediate dispatch.
    phases = [hand["emit"][0], hand["back"][-1], hand["emit"][2]]
    xyz = geometry.chart(log["faces"]).xyz
    axes = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    indices = np.argmax(axes @ xyz.T, axis=1)
    args = (data, xyz[indices], phases)
    return dict(
        home=h,
        relay=other,
        corners=indices.tolist(),
        phases=phases,
        forward=compare(*args),
        positive=compare(*args, positive=True),
        swap=compare(*args, first="close", second="rate"),
        no_slope=compare(*args, slope=False),
    )


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    print(r["corners"], r["phases"])
    for key in ["forward", "swap", "no_slope"]:
        print(key, r[key]["max_imag"], r[key]["max_recurrence_residual"])
        for test in ["modular_gain", "constant_gain"]:
            print(
                test, {k: v for k, v in r[key][test].items() if not isinstance(v, list)}
            )
