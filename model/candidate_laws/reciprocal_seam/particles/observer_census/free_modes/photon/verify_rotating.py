"""Full-camera cross-check and a rotating control using actual camera lines."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import binom
from delay_pair import camera, need

here = Path(__file__).parent
_, _, _, source, _, _, K, _, _ = camera()
r = json.loads((here / "matched.json").read_text())
result = json.loads((here / "rotating.json").read_text())
k, V = np.linalg.eigh(K)
theta = np.arccos(1 - k / 18)
single = np.sum(abs(k[:, None] - k) < 1e-8, axis=1) == 1
i, j = np.triu_indices(len(k), 1)
beats = theta[j] - theta[i]
order = np.argsort(beats)
separation = np.minimum(
    np.diff(np.r_[-1, beats[order]]), np.diff(np.r_[beats[order], 1])
)
need(
    separation[(single[i] & single[j])[order]].min() > result["beat_separation_lower"],
    "Frequency differences",
)
c = np.zeros(len(K), complex)
c[r["faces"]] = np.array(r["coefficients"]) @ np.array([1, 1j])
nu = 3 * np.sin(theta)
u = V * ((nu - 1j * k / 6) / np.sqrt(36 * nu))
g = u.T @ c
ids = np.argsort(-abs(g) * single)[:2]
restricted = np.linalg.norm(g[~single]) ** 2 + np.linalg.norm(g[ids]) ** 2
need(
    restricted < result["two_plus_repeated_upper"]
    and np.linalg.norm(g) ** 2 < result["all_one_upper"],
    "Weight",
)
# The two-line projection maximizes the one-particle click among simple pairs.
b = g[ids] / np.linalg.norm(g[ids])
F = np.array([b, [-b[1].conjugate(), b[0].conjugate()]]).T
need(np.linalg.norm(F.conj().T @ F - np.eye(2)) < 1e-12, "Basis")
delays = np.arange(1 + result["positive_pairs"])
returns = F.conj().T @ (np.exp(-1j * delays[:, None, None] * theta[ids, None]) * F)
split = np.ptp(np.linalg.svd(returns, compute_uv=False), axis=1)
mix = abs(returns[:, 0, 1]).max()
need(split.max() < 1e-12 and mix > 0.9, "Actual rotating pair")
L = np.abs(c) @ (
    4 / 3 * np.exp(np.linalg.norm(u, axis=1) ** 2 / 2)
    + np.exp(2 * np.linalg.norm(u, axis=1) ** 2) / 6
)
rate = abs(np.vdot(b, g[ids])) ** 2 / L**2
need(rate < result["rotation_rate_upper"], "Control bound")
obs = r["records"]["selected"]
need(
    abs(
        binom.sf(obs["coincidences"] - 1, r["per_setting"], result["observed_lower"])
        - 0.01 / 14
    )
    < 1e-9,
    "Confidence",
)
print("Lines", k[ids], "max mixing", mix, "one-quantum rate", rate)
# Check the prior packet projection conclusion without assuming support on it.
f = u[source] / np.linalg.norm(u[source])
overlap = sum(sorted(abs(f[single]) ** 2)[-2:]) + np.linalg.norm(f[~single]) ** 2
need(overlap < 0.18 < r["target_one_lower"], "Packet overlap")
print("Max target weight", overlap, "prior lower bound", r["target_one_lower"])
