"""Check the temporal send in face coordinates and by the free electric recurrence."""

from pathlib import Path
import json
import numpy as np
from scipy.linalg import sqrtm
from scipy.stats import beta
from matched import panel, need, load_chart, signed_incidence
from camera import PAIR

here = Path(__file__).parent
r = json.loads((here / "timing.json").read_text())
old = json.loads((here / "same_lines.json").read_text())
setup, _, _, _, _, _, K, _, j = panel()
need(
    setup["manifest_sha256"] == old["manifest"] == r["calibration"]["manifest_sha256"],
    "Manifest",
)
# sin(n theta) = (nu/3) U_(n-1)(1-k/18). Integer scaled columns.
I = np.eye(len(K), dtype=object)
prev = np.zeros(len(K), dtype=object)
now = I[:, j]
for t in range(1, 50):
    need(K[j] @ now != 0, "Pure delay overlap")
    prev, now = now, (18 * I - K) @ now - 81 * prev

nu = sqrtm(K - K @ K / 36).real
step = np.eye(len(K)) - K / 18 - 1j * nu / 3
G = np.linalg.solve(36 * nu, K)
W = sqrtm(G).real
z = 3 * W[j]
target = 3 * W @ (np.array(old["weights"]) @ np.array([1, 1j]))
c = np.array(r["coefficients"]) @ np.array([1, 1j])
times = np.arange(r["opportunities"]) * r["spacing"]
longstep = np.linalg.matrix_power(step, r["spacing"])
Z = [z]
for _ in times[1:]:
    Z.append(longstep @ Z[-1])
Z = np.array(Z)
need(
    np.linalg.norm(Z.T @ c - target) < 1e-9 and abs(np.vdot(target, z)) < 1e-11,
    "One packet",
)
need(
    abs(
        np.average(abs(Z.conj() @ target) ** 2 / (z @ z), weights=abs(c) ** 2)
        - r["marked_target_given_one"]
    )
    < 1e-10,
    "Time mark",
)
# Explicit plus and minus coherent arms with source and receiver normalization.
records = r["records"]
for name, B, d in [("home", z[None, :], np.ones(1)), ("timed", Z, c)]:
    B = np.vstack([B, -B])
    w = np.r_[d, -d] / (2 * sum(abs(d)))
    m = np.linalg.norm(B, axis=1) ** 2
    gram = np.exp(B.conj() @ B.T - (m[:, None] + m) / 2)
    p = np.vdot(w, gram @ w).real
    if name == "timed":
        need(
            abs(p - r["selection"]) < 1e-11
            and abs(np.linalg.norm(B.T @ (w * np.exp(-m / 2))) ** 2 / p - r["single"])
            < 1e-10,
            "Odd sector",
        )
    J = [old["faces"].index(v) for v in [75, 72]]
    R = np.vstack([l * W[J] for l in [-1, 1, -2, 2]])
    s = np.linalg.norm(R, axis=1) ** 2
    for t in [13, 49]:
        h = R @ np.linalg.matrix_power(step, t) @ B.T
        vac = np.exp(-h - (s[:, None] + m) / 2)
        for key, l in zip(("x", "X", "y", "Y"), (1, -1, -1j, 1j)):
            a = np.kron([8, -8, -1, 1], [1, l]) * np.exp(s / 2)
            a /= sum(abs(a))
            prob = abs(a @ vac @ w) ** 2 / p
            need(
                abs(prob - records[name + str(t) + key]["prediction"]) < 1e-11,
                "Direct vacuum overlap",
            )

# Early independent read using real electric field increments only.
_, _, faces, _ = load_chart()
row = np.array([dict(signed_incidence(faces)[PAIR]).get(i, 0) for i in old["faces"]])
sigma = np.sqrt(9 * row @ np.linalg.solve(nu, row))
x = 3 * np.eye(len(K))[j]
mag = np.zeros_like(x)
read = []
for t in range(times[-1]):
    read.append(row @ x)
    mag -= K @ x / 3
    x += mag / 3
pre = np.r_[0, np.array(read)[times[1:] - 1]] / sigma
p = (1 + np.exp(-0.98) * np.average(np.cos(1.4 * pre), weights=abs(c))) / 2
need(abs(p - records["pre"]["prediction"]) < 1e-10, "Early signal")
rng = np.random.default_rng(r["seed"])
n = r["per_setting"]
eps = 0.005 / len(records)
for rec in records.values():
    x = rec["clicks"]
    need(
        x == rng.binomial(n, rec["prediction"])
        and np.allclose(
            rec["interval"],
            [beta.ppf(eps, x, n - x + 1), beta.ppf(1 - eps, x + 1, n - x)],
            rtol=0,
            atol=1e-12,
        ),
        "Counts",
    )
print(
    "Verified 49 short-delay exclusions, packet, selection, early return and",
    len(records),
    "count banks.",
)
