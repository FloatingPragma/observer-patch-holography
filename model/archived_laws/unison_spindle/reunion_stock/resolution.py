"""Use the recorded electric and loop answers once each and bound the information loss."""

import json

import numpy as np
from scipy.special import expit

from . import read, response, moments


def coefficients(p):
    v = p * (1 - p)
    a = 1 - 2 * p
    return v, a, 1 - 6 * v, a * (1 - 12 * v)


def recover(system, p, third, fourth):
    """The two inputs are directional cumulant derivatives, not raw moments."""
    _, scale, F, _, _, cubic, quartic = system
    n, k = F.shape
    v, a, b, c = coefficients(p)
    values = np.linalg.solve(quartic, fourth)
    U = values[: n * k].reshape(n, k) / scale[:, None] ** 3
    known = 3 * a / (4 * b)
    correction = (((F @ F.T) * scale) ** 2 * (F @ U.T)) @ known
    return np.linalg.solve(cubic, third - correction) * 4 * b / scale**3


def derivatives(system, p, r, T):
    """Third and fourth derivatives in independent-choice and pair directions."""
    _, factor, F, Z, *_ = system
    v, a, b, c = coefficients(p)
    X = (F @ F.T) * factor
    Y = (Z @ F.T) * factor
    B = T - np.diag(T.diagonal())
    third = (X**3) @ (b * r) + 3 * ((X**2) * (X @ B)) @ a
    fourth = (
        (Y**4) @ (c * r)
        + 4 * ((Y**3) * (Y @ B)) @ b
        + 3 * ((Y**2 * a) @ B * (Y**2)) @ a
    )
    return third, fourth


def motion(D, g):
    test = response.tangent(D, g)
    w = np.array(test["direction"])
    p = expit(g * np.log(4))
    U = np.linalg.svd(D, full_matrices=False)[0]
    Q = np.eye(len(g)) - U @ U.T
    Z = (w * (1 - 2 * p) / Q.diagonal())[:, None] * Q
    return p, w, (Z + Z.T) / 2, test["margin"]


def score(system, p, Sigma, observed):
    """An unbiased first-order cumulant comparison about the product reference."""
    transform, scale, F, Z, *_ = system

    def readout(probes):
        B = probes @ transform.T
        signal = (probes @ F.T) * scale
        v, a, b, c = coefficients(p)
        second = (signal**2) @ v + np.sum((B @ Sigma) * B, axis=1)
        third = (signal**3) @ (v * a)
        fourth = (signal**4) @ (v * b)
        y = B @ observed
        return (
            y**3 - 3 * y * second - third,
            y**4 - 6 * y * y * second - 4 * y * third + 3 * second**2 - fourth,
        )

    return recover(system, p, readout(F)[0], readout(Z)[1])


def fourth_noise(system, p, Sigma, s):
    """Norm of the highest Gaussian chaos of the entropy estimator."""
    transform, scale, F, Z, _, cubic, quartic = system
    v, a, b, c = coefficients(p)
    n, k = F.shape
    left = np.linalg.solve(cubic.T, s * (4 * b / scale**3))
    w = (
        -((left[:, None] * ((F @ F.T) * scale) ** 2).T @ F)
        * (3 * a / (4 * b * scale**3))[:, None]
    )
    rhs = np.zeros(len(Z))
    rhs[: n * k] = w.ravel()
    coef = np.linalg.solve(quartic.T, rhs)
    A = Z @ transform.T @ np.linalg.cholesky(Sigma)
    A2 = (A[:, :, None] * A[:, None, :]).reshape(len(Z), k * k)
    noise = (A2.T * coef) @ A2
    return np.sqrt(24) * np.linalg.norm(noise)


def bound(D, p, w, T, margin, Sigma):
    X = np.linalg.solve(np.linalg.cholesky(Sigma), D.T).T
    v = p * (1 - p)
    R2 = np.linalg.norm(X, 2) ** 2 * np.sum(np.maximum(p, 1 - p) ** 2)
    moment = v @ np.sum(X**2, axis=1)
    norm = (w * w / v).sum() + np.sum(np.triu(T**2 / np.outer(v, v), 1))
    tail = R2**2 * moment * np.exp(R2) / 6
    return dict(
        radius_sq=float(R2),
        rms_sq=float(moment),
        score_sq=float(norm),
        tv=float(margin * np.sqrt(norm * tail)),
    )


def redact(info, tape, key, cut):
    layout = {
        k: info[k] for k in ("level", "faces", "partners", "neighbors", "ballots")
    }
    mesh = read.reader.layout(layout)
    records = read.words(info, mesh)[:2]
    gain = records[:, :, 2] - records[:, :, 0]
    joint = key.startswith("L3")
    selected = cut["disjoint"] if joint else list(range(len(cut["choices"])))
    rows = [cut["choices"][i] for i in selected]
    edges = np.array([z["edge"] for z in rows])
    q = np.array([z["sign"] for z in rows])
    g = np.array([z["like"][0] - z["like"][1] for z in rows])
    # Redact the intermediate location. Put all selected discrepancies at B for
    # the baseline and forecast both linear increments from earlier settings.
    gain[1, edges] = -q * np.array([z["initial"] for z in rows])
    measured = (tape["close"][1] + (tape["lo"][2] + tape["hi"][2]) / 2) / 2
    return (
        layout,
        tape["lo"][0] - tape["hi"][0],
        gain,
        edges,
        q,
        g,
        measured,
        (tape["rate"][2].copy() if joint else None),
    )


def answers(info, opening, gain, edges, q, g, measured, loop_report):
    mesh = read.reader.layout(info)
    mean = response.base(info, opening, mesh, gain, 1)
    closing, loops = mean(gain[1])
    inst = response.kg.instrument(info)
    P, V = inst["P"][:, :8], inst["V"][:, :8] * inst["sgn"][:, None]
    electric, loop = response.assemble(inst, edges, q, np.zeros(len(g)), loops)
    residual = (measured - closing) @ P
    D = electric[:, :8]
    Sigma = 1.5 * P.T @ P
    if loop_report is not None:
        residual = np.r_[residual, response.magnetic(loop_report - loops) @ V]
        D = np.column_stack((D, loop[:, :8]))
        Sigma = np.block(
            [[Sigma, np.zeros((8, 8))], [np.zeros((8, 8)), 39 / 25 * V.T @ V]]
        )
    return D, g, Sigma, residual


def check(info, tape, key, cut):
    D, g, Sigma, obs = answers(*redact(info, tape, key, cut))
    if np.min(np.linalg.eigvalsh(Sigma)) < 1.49:
        raise ArithmeticError("meter covariance below assumed floor")
    p, w, T, margin = motion(D, g)
    s = -g * np.log(4)
    system = moments.system(D, g)
    pred = recover(system, p, *derivatives(system, p, w, T))
    err = np.max(abs(pred - w))
    if err > 1e-6:
        raise ArithmeticError("unstable inversion")
    reading = s @ score(system, p, Sigma, obs - D.T @ p)
    noise = fourth_noise(system, p, Sigma, s)
    return dict(
        derivative=float(s @ w),
        error=float(err),
        margin=float(margin),
        estimate=float(reading),
        noise_floor=float(noise),
        **bound(D, p, w, T, margin, Sigma),
    )


def run(data, extra, large):
    cuts = json.loads((read.HERE / "response.json").read_bytes())
    report = {}
    for job in read.jobs(data, extra, large):
        k = job[1]
        if k in cuts:
            _, info, tape = read.extract(job)
            report[k] = check(info, tape, k, cuts[k])
            print(k, report[k], flush=True)
    if report.keys() != cuts.keys():
        raise ValueError("missing cut")
    return report


if __name__ == "__main__":
    result = run(**vars(read.parser().parse_args()))
    (read.HERE / "resolution.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
