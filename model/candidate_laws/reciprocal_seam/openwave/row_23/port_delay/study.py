"""Binary scale contrasts on the three Level 1 strict contacts. Run from RER."""

import json
from math import log
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import signm, sqrtm
from scipy.optimize import linprog
from scipy.stats import beta, binom

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import (
    acquire as source,
)

HERE = Path(__file__).resolve().parent
BAND = 4.5
MAX_DELAY = 256
HELD = (1, 2, 3, 13, 150, 151, 1024)


def setup(mounted=False):
    # Chart only. No counts, single or double, are read from the previous test.
    t, C, A, _, strict, archive = source.chart(1, mounted)
    source.check_operations()
    B = C.toarray() / np.sqrt(A)
    K = B.T @ B
    z = np.sqrt(A / A.sum())
    zero = np.outer(z, z)
    identity = np.eye(len(A))
    live = identity - zero
    assert np.linalg.eigvalsh(K)[1] > 1.1 and np.linalg.eigvalsh(K)[-1] < 9
    # Classical calibration without resolving a frequency. Newton iteration.
    H = K @ (identity - K / 36) + zero
    X = identity / 3
    for _ in range(10):
        X = X @ (3 * identity - H @ X @ X) / 2
    assert np.linalg.norm(H @ X @ X - identity) < 1e-12
    Y = identity - K / 18
    F = (identity - signm(K - BAND * identity)) / 2
    assert np.linalg.norm(F @ F - F) < 1e-11
    assert np.linalg.norm(z @ B.T) < 1e-12
    edges = {e: -sign * B[t.seams.index(e)] for e, sign in strict.items()}
    return dict(
        K=K, Y=Y, X=X, low=F, live=live, zero=zero, edges=edges, archive=archive
    )


def analyzer(Y, n, side):
    # +1 low and -1 high for D=3. Neither output requires counts in the other.
    prev = np.eye(len(Y))
    now = Y
    for _ in range(n):
        prev, now = now, 2 * Y @ now - prev
    return (np.eye(len(Y)) + side * prev) / 2


def calibration(a, kick, readout):
    return 1.5 * kick @ a["X"] @ readout @ kick


def source_vectors(a, kick, control):
    K = a["K"]
    identity = np.eye(len(K))
    # Symmetric quadratures of a sharp charge pulse followed by the inverse.
    omega = sqrtm(K @ (identity - K / 36) + a["zero"]).real
    q = kick / 3
    b = np.linalg.solve(6 * sqrtm(omega).real, omega @ q + 1j * (kick - K @ q / 6))
    R = identity - K / 18 - 1j * (omega - a["zero"]) / 3
    if control:
        b = sqrtm(identity + np.linalg.solve(9 * identity + K, K)).real @ b
    assert np.linalg.norm(R.conj().T @ R - identity) < 1e-12
    return R, b


def single_click(R, b, delay, side):
    delayed = np.linalg.matrix_power(R, delay) @ b
    c = (b + side * delayed) / 2
    return -np.expm1(-np.vdot(c, c).real)


def projector(a):
    # Sparse exact offline estimator. Only the chart is used in the design.
    lam = np.linalg.eigvalsh(a["K"])[1:]
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    H = (1 - np.cos(np.outer(theta, np.arange(MAX_DELAY + 1)))) / 2
    H[:, 0] = 1
    H = np.column_stack((H, 1 - H[:, 1:]))
    target = (lam < BAND).astype(float)
    dictionary = np.column_stack((H, -H))
    fit = linprog(
        np.ones(dictionary.shape[1]), A_eq=dictionary, b_eq=target, bounds=(0, None)
    )
    assert fit.success
    first, last = np.split(fit.x, 2)
    keep = np.flatnonzero(abs(first - last) > 1e-7)
    coeff = np.linalg.lstsq(H[:, keep], target, rcond=None)[0]
    choices = [(0, 1)] + [
        (int(j), -1) if j <= MAX_DELAY else (int(j - MAX_DELAY), 1) for j in keep if j
    ]
    lookup = {j: c for j, c in zip(keep, coeff, strict=True)}
    low = np.array([lookup.get(0, 0.0), *[lookup[j] for j in keep if j]])
    high = np.eye(len(low))[0] - low
    filters = np.array([analyzer(a["Y"], n, s) for n, s in choices])
    # Check the whole operator, including all off-band spectator directions.
    delta = (np.einsum("i,ijk->jk", low, filters) - a["low"]) @ a["live"]
    err = np.linalg.norm(delta, 2)
    assert err < 1e-10
    return choices, np.array([low, high]), filters, err


def exact_guard(probs, ref, N, uncertainty=0.002):
    # One-sided Clopper-Pearson intervals for one independent binary counter.
    # Worst low-port count and worst high-port count on the planted model
    # each have excluded probability <= 1/600. Test error is separately <= 1/600 per tail.
    risk = 0.01 / 6
    plus, minus = probs
    upper = int(binom.ppf(1 - risk, N, plus))
    lower = int(binom.ppf(risk, N, minus))
    assert (
        binom.sf(upper, N, plus) <= risk + 1e-12
        and binom.cdf(lower - 1, N, minus) <= risk + 1e-12
    )
    qhi = beta.ppf(1 - risk, upper + 1, N - upper)
    qlo = beta.ppf(risk, lower, N - lower + 1)
    return float(
        np.log1p(-qlo)
        / np.log1p(-qhi)
        * ref[0]
        / ref[1]
        * (1 - uncertainty)
        / (1 + uncertainty)
    )


def finite_bound(w, ref, total):
    # Simultaneous event bound under a prespecified 0..1.5 multiplier envelope.
    # Samples are independent across the two sides, delays and contacts.
    # Allocate by absolute weights, leave a minimum even if a coefficient is tiny.
    portion = np.max(abs(w), axis=0)
    N = np.ceil(total * portion / portion.sum()).astype(int)
    p = -np.expm1(-1.5 * ref / 54)
    t = log(2 * 3 * len(N) / 0.005)
    h = np.sqrt(2 * p * t / N) + 2 * t / (3 * N)
    assert max(p + h) < 1
    remainder = abs(w) @ (h**2 / (2 * (1 - p - h) ** 2))
    t = log(2 * 6 / 0.005)
    variance = w**2 @ (p / (1 - p) / N)
    cap = np.max(abs(w) / ((1 - p) * N), axis=1)
    return np.sqrt(2 * variance * t) + 2 * t / 3 * cap + remainder, int(sum(N))


def run(mounted=False):
    a = setup(mounted)
    choices, w, filters, err = projector(a)
    record = []
    seed = {}
    for edge, u in a["edges"].items():
        f = {n: np.array([analyzer(a["Y"], n, s) for s in (1, -1)]) for n in HELD}
        C = {n: np.array([calibration(a, u, F) for F in g]) for n, g in f.items()}
        hard_cal = np.array(
            [calibration(a, u, F) for F in (a["low"], np.eye(len(u)) - a["low"])]
        )
        ref = np.array([calibration(a, u, F) for F in filters])
        np.testing.assert_allclose(w @ ref, hard_cal, atol=1e-12, rtol=0)
        exposure = hard_cal / hard_cal.sum()
        selected = [calibration(a, u, a["low"] @ F) for F in f[3]]
        factor = selected[0] / C[3][0] - selected[1] / C[3][1]
        budget, shots = finite_bound(w, ref, 30_000_000)
        cases = {}
        for planted in (False, True):
            R, b = source_vectors(a, u, planted)
            click = {
                n: np.array([single_click(R, b, n, s) for s in (1, -1)]) for n in HELD
            }
            mu = -np.log1p(-click[3])
            # Only the low side at D=3 for the constant-strength calibration.
            estimate = mu / C[3]
            if edge == (1, 3):
                seed[planted] = float(estimate[0])
            residual = max(
                np.max(abs(x + np.expm1(-seed[planted] * C[n])))
                for n, x in click.items()
            )
            delayed = np.array([single_click(R, b, *pair) for pair in choices])
            hard = w @ (-np.log1p(-delayed))
            truth = np.array(
                [np.vdot(b, F @ b).real for F in (a["low"], np.eye(len(u)) - a["low"])]
            )
            np.testing.assert_allclose(hard, truth, rtol=0, atol=1e-12)
            soft = 54 * estimate
            broad = 54 * hard / hard_cal
            if planted:
                assert soft[1] > soft[0] and broad[1] > broad[0]
                assert soft[1] - soft[0] > factor * (broad[1] - broad[0])
            else:
                assert max(abs(soft - 1)) < 1e-10 and max(abs(broad - 1)) < 1e-10
            # Unconditional mark of the two possible equal histories. A delayed
            # path carries the same click probabilities; no rare source flag.
            miss = max(
                abs(v - single_click(R, R @ b, n, s))
                for n, row in click.items()
                for v, s in zip(row, (1, -1))
            )
            assert miss < 1e-12
            cases["planted" if planted else "registered"] = dict(
                click={n: x.tolist() for n, x in click.items()},
                broad_click=delayed.tolist(),
                max_flat_prediction_error=float(residual),
                soft_gain=soft.tolist(),
                soft_ratio=float(soft[1] / soft[0]),
                hard_gain=broad.tolist(),
                hard_ratio=float(broad[1] / broad[0]),
                guard_4m=exact_guard(click[3], C[3], 4_000_000) if planted else None,
                hard_difference_error=float(54 * (budget / hard_cal).sum()),
            )
        record.append(
            dict(
                owners=edge,
                soft_ref=C[3].tolist(),
                ref={n: x.tolist() for n, x in C.items()},
                plan_cal=ref.tolist(),
                hard_ref=hard_cal.tolist(),
                sharp_low_fraction=float(exposure[0]),
                monotone_factor=float(factor),
                reconstruction_shots=shots,
                cases=cases,
            )
        )
    return dict(
        level=1,
        release=source.native.RELEASE,
        manifest_sha256=source.PINS[0],
        archive_sha256=a["archive"],
        band=BAND,
        choices=choices,
        weights=w.tolist(),
        residual=float(err),
        records=record,
    )


if __name__ == "__main__":
    print(json.dumps(run("--mounted" in sys.argv), indent=2))
