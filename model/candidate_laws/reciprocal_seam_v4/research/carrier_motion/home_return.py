"""Recover a return, up to local phases and conjugation, at a single detector.

The receiver is station zero in its own list. Calibrate on nine localized
launches only. All pulses and all occupancy questions act at home.
"""

import json
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.linalg import qr

from .journal_return import gram
from .registration import HERE, digest

PILOT = HERE / "home_replies.json"
DEN = 10**13
EPS = 2e-13


def pulse_bound(frequencies):
    p = np.asarray(frequencies) / DEN
    # Differences of a constant and one sinusoid. Use the larger denominator.
    d = np.diff(p)
    i = 1 + int(np.argmax(abs(d[1:3])))
    c = (abs(d[i - 1] + d[i + 1]) + 4 * EPS) / (2 * (abs(d[i]) - 2 * EPS))
    if not 0 < c < 1e-10:
        raise ValueError("Local turn is not calibrated to a quarter period")
    return c


def contrast(row, p, home):
    m, n, one, two = row
    a, b = one / DEN, two / DEN
    # q = conjugate(a_n) r_{n-m} a_m, averaged on the preparation.
    return home[n - m] * p[m] + (p[n] - b) / 4 + 1j * (p[n] + b - 2 * a) / 4


def reconstruct(observer):
    cap = pulse_bound(observer["quarter"])
    eq = 3 * EPS + 2 * cap
    sites = observer["sites"]
    p = np.array([r["plain"] for r in sites], float) / DEN
    assert p.shape == (9, 26) and p[0, 0] == 1 and min(p[0]) > 0.003
    assert abs(p.sum(axis=0) - 1).max() < 9 * EPS
    h = np.sqrt(p[0]).astype(complex)
    unit_error = np.zeros(26)
    for n, rec in enumerate(sites[0]["pulse"], start=2):
        m, k = rec[:2]
        assert k == n and 0 < m < n
        q = contrast(rec, p[0], p[0])
        assert abs(q) > 0.001
        phi = h[m] * h[n - m] * q.conjugate()
        h[n] *= phi / abs(phi)
        unit_error[n] = unit_error[m] + unit_error[n - m] + 2 * eq / abs(q)
    # The undetermined phase at the first return advances linearly.
    # Fix the phase at the largest plain reading for each other station.
    r = np.zeros((26, 9), complex)
    bound = np.zeros((26, 9))
    r[:, 0] = h
    bound[:, 0] = EPS / abs(h) + abs(h) * unit_error
    for j in range(1, 9):
        i = np.argmax(p[j])
        a = sqrt(p[j, i])
        assert a > 0.45
        r[i, j] = a
        bound[i, j] = EPS / a
        for rec in sites[j]["pulse"]:
            m, n = rec[:2]
            assert m < n and i in (m, n)
            k = n if m == i else m
            q = contrast(rec, p[j], p[0])
            z = q / (a * h[n - m])
            r[k, j] = z.conjugate() if m == i else z
            b = abs(h[n - m])
            bound[k, j] = eq / (a * b) + unit_error[n - m] + 2 * EPS * (a**-2 + b**-2)
    assert bound.min() > 0
    free = np.linalg.lstsq(r[:-1], r[1:], rcond=None)[0]
    least = np.linalg.svd(r[:-1], compute_uv=False)[-1]
    error = (np.linalg.norm(bound[1:]) + np.linalg.norm(bound[:-1])) / least
    assert least > 0.21
    assert np.linalg.norm(free.conj().T @ free - np.eye(9)) < 1e-7
    return (
        r,
        bound,
        free,
        {
            "cosine_bound": cap,
            "row_bound": np.linalg.norm(bound),
            "least": least,
            "return_bound": error,
            "unitarity": np.linalg.norm(free @ free.conj().T - np.eye(9), 2),
        },
    )


def times(r):
    # Begin with the best separated rows in a pivoted factorization.
    # Allow a local exchange. No other receiver supplies a setting.
    picked = sorted(map(int, qr(r.T, pivoting=True)[2][:9]))

    def least(x):
        return np.linalg.svd(r[x], compute_uv=False)[-1]

    for _ in range(5):
        choices = [
            sorted([x for x in picked if x != j] + [i])
            for i in range(len(r))
            if i not in picked
            for j in picked
        ]
        best = max(choices, key=least)
        if least(best) < least(picked) + 0.0001:
            break
        picked = best
    assert least(picked) > 0.09
    return picked


def design(r, turns):
    labels = [[j, j, 0] for j in turns]
    labels.extend([i, j, k] for i, j in combinations(turns, 2) for k in (1, 2))
    rows = np.stack([r[j] + (1j**k - 1) * r[j - i, 0] * r[i] for i, j, k in labels])
    fx = rows.conj()[:, :, None] * rows[:, None, :]
    mat = np.einsum("nij,kji->nk", fx, np.stack(list(gram()))).real
    return labels, mat, fx.trace(axis1=1, axis2=2).real / 9


def plan(observer):
    r, bound, _, proof = reconstruct(observer)
    turns = times(r)
    labels, mat, _ = design(r, turns)
    # The left null vector of the traceless columns gives the trace law.
    # Drop the row with the largest coefficient and check it separately.
    u, _, _ = np.linalg.svd(mat, full_matrices=True)
    drop = int(np.argmax(abs(u[:, -1])))
    reduced = np.delete(mat, drop, axis=0)
    least = np.linalg.svd(reduced, compute_uv=False)[-1]
    return {
        "calibration": proof,
        "turns": turns,
        "omit": drop,
        "least": least,
        "row_error": bound.max(),
        "questions": [x for j, x in enumerate(labels) if j != drop],
    }


def make():
    inp = json.loads(PILOT.read_bytes())
    assert inp["denominator"] == DEN
    return {
        "manifest_sha256": inp["manifest_sha256"],
        "input": digest(PILOT),
        "receivers": {n: plan(lab) for n, lab in inp["receivers"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
