"""Check receiver coverage with face coordinates and explicit coherent branches."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space, sqrtm
from scipy.stats import binom
from matched import panel, need

here = Path(__file__).parent
r = json.loads((here / "acceptance.json").read_text())
prior = json.loads((here / "matched.json").read_text())
setup, _, _, _, labels, _, K, active, j = panel()
need(
    json.loads(json.dumps(setup)) == r["calibration"] == prior["calibration"],
    "Calibration",
)
nu = sqrtm(K - K @ K / 36).real
U = np.eye(len(K)) - K / 18 - 1j * nu / 3
G = np.linalg.solve(36 * nu, K)
W = sqrtm(G).real
z = 3 * W[j]
m = z @ z
f = z / np.sqrt(m)
A = np.vstack([W[active] @ np.linalg.matrix_power(U, t) for t in [13, 49]])
h = A @ z
# Independently build the normalized controller as 800 possible displacements.
# Only eight terms in each row of R are used.
d = np.repeat([-1.0, 1.0, -2.0, 2.0], 200)
Y = np.tile(A, (4, 1)) * d[:, None]
L = np.linalg.norm(Y, axis=1) ** 2
R = []
for t, face, ref in r["settings"]:
    x = labels.index(face) + (100 if t == 49 else 0)
    y = labels.index(ref) + (100 if t == 49 else 0)
    b = np.zeros(200, complex)
    b[x], b[y] = h[y], -h[x]
    c = np.kron([8, -8, -1, 1], b) * np.exp(L / 2)
    R.append(c / sum(abs(c)))
R = np.array(R)
R0 = R * np.exp(-L / 2)
D = -R0 @ Y
need(np.linalg.norm(D @ f) < 1e-10, "Predicted null")
Z = null_space(f[None, :])
H = (D @ Z).conj().T @ (D @ Z)
minimum = np.sqrt(np.linalg.eigvalsh(H)[0])
need(abs(minimum - r["amplitudes"][0]) < 1e-11 and minimum > 0.038, "Minimum")
early = null_space(np.vstack([D[:99], f]))
need(early.shape == (103, 3), "Missed subspace")
late = np.linalg.norm(np.linalg.inv(D[99:] @ early), ord=2) ** -1
need(abs(late - r["late_min"]) < 1e-11, "Late coverage")
T = R0 @ np.exp(Y @ Y.conj().T) @ R0.conj().T - D @ D.conj().T
tail = np.linalg.norm(T, ord=2)
need(abs(tail - r["tail_squared"]) < 1e-12 and tail < 2e-7, "Higher occupations")
for key, packet in [("selected", z), ("one_step_late", U @ z)]:
    b = Y @ packet
    amp = R0 @ (np.exp(-b) - np.exp(b)) / (2 * np.sqrt(np.sinh(m)))
    need(
        abs(np.linalg.norm(amp) ** 2 - r["predicted_sums"][key]) < 1e-16,
        "Count probabilities",
    )
need(
    not any(r["counts"]["selected"])
    and np.exp(-r["sum_upper"] * r["trials_per_setting"]) <= 0.00900000001,
    "Zero bound",
)
p = r["orthogonal_one_upper"]
need(
    (0.038 * np.sqrt(p) - np.sqrt(2e-7) - 1e-10) ** 2 >= r["sum_upper"] - 1e-18,
    "Inversion",
)
s = prior["records"]["selected"]
need(
    binom.sf(s["coincidences"] - 1, prior["per_setting"], s["interval"][0]) < 0.001,
    "Prior sampling",
)
# Direct maximum joint probability at 91.12% one in the component.
a, b = prior["match"], prior["odd_tail"]
need(
    0.9112 < a / (a + b)
    and (np.sqrt(0.9112 * a) + np.sqrt(0.0888 * b)) ** 2 / prior["normalizer"] ** 2
    < s["interval"][0],
    "Prior endpoint",
)
print("Minimum, late recovery, tail and target bound", minimum, late, tail, 0.9112 - p)
