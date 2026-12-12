"""Recompute the collective count witness in face coordinates, without eigenvectors."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm
from scipy.stats import binom
from matched import panel, need

r = json.loads(Path(__file__).with_name("matched.json").read_text())
setup, _, _, _, labels, lengths, K, active, j = panel()
need(
    json.loads(json.dumps(setup)) == r["calibration"]
    and labels == r["faces"]
    and max(lengths) == r["longest_route"],
    "Panel",
)
# One-step positive-frequency advance and Gram matrix of unit windings.
eye = np.eye(len(K))
nu = sqrtm(K - K @ K / 36).real
advance = eye - K / 18 - 1j * nu / 3
G = np.linalg.solve(36 * nu, K)
need(np.linalg.norm(advance.conj().T @ advance - eye) < 1e-10, "Unitary")
m = 9 * G[j, j]
B = G[np.ix_(active, active)]
c = np.array(r["coefficients"]) @ np.array([1, 1j])


def overlaps(t):
    return 3 * (G @ np.linalg.matrix_power(advance, t))[active, j]


h = overlaps(49)
need(np.max(abs(B @ c - h / np.sqrt(m))) < 1e-11, "Fit")
# 400 coherent bras including their Gaussian factors. Use the full Gram.
d = np.repeat([-1.0, 1.0, -2.0, 2.0], len(c))
S = np.tile(B, (4, 4)) * np.outer(d, d)
w = np.kron([8.0, -8.0, -1.0, 1.0], c) / 12
L = np.sum(abs(w) * np.exp(np.diag(S) / 2))


def norm(mat):
    return np.vdot(w, mat @ w).real


total = norm(np.exp(S))
one = norm(S)
target = abs(np.vdot(w, d * np.tile(h, 4))) ** 2 / m
need(abs(norm(S**3 / 6)) < 1e-12, "Three")
need(abs(np.vdot(c, (B**3) @ c).real / 6) > 1e-5, "Uncancelled three")
need(
    abs(L - r["normalizer"]) < 1e-10 and abs(total - one - r["odd_tail"]) < 1e-11,
    "Meter",
)


def prob(h):
    y = np.tile(h, 4) * d
    return abs(np.vdot(w, np.exp(y) - np.exp(-y))) ** 2 / (4 * np.sinh(m) * L**2)


for name, p in dict(
    selected=prob(h), wrong_time=prob(overlaps(13)), one=target / L**2
).items():
    need(abs(p - r["records"][name]["probability"]) < 1e-12, name)
lo = r["records"]["selected"]["interval"][0]
need(
    abs(
        binom.sf(r["records"]["selected"]["coincidences"] - 1, r["per_setting"], lo)
        - 0.01 / 14
    )
    < 1e-9,
    "Binomial",
)
for key, a in [("any_one_lower", one), ("target_one_lower", target)]:
    p = r[key]
    upper = (np.sqrt(p * a) + np.sqrt((1 - p) * (total - a))) ** 2
    need(p < a / total and abs(upper - lo * L**2) < 1e-10, "Increasing branch")
    print(key, p)
print(
    "Three-quantum squared norm before and after cancellation",
    np.vdot(c, (B**3) @ c).real / 6,
    norm(S**3 / 6),
)
