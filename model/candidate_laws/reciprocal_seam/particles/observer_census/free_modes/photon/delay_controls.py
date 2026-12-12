"""Independent numerical check using signed free evolution in face coordinates."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space, sqrtm
from delay_pair import camera, need, TAPS, D, N


def main():
    r = json.loads(Path(__file__).with_name("delay_pair.json").read_text())
    _, _, _, j, _, _, K, _, _ = camera()
    I = np.eye(len(K))
    root = sqrtm(K).real
    nu = sqrtm(K - K @ K / 36).real
    U = I - K / 18 - 1j * nu / 3
    need(np.linalg.norm(U.conj().T @ U - I) < 1e-10, "Free step")
    f = root[:, j] / np.sqrt(K[j, j])
    current = I
    H = np.zeros_like(I)
    for t in range(1, N + 1):
        current = U @ current
        H += TAPS.get(t, 0) * current.real / D
    H = (H + H.T) / 2
    score = f @ H @ f
    ceiling = np.linalg.eigvalsh(H)[-2]
    need(
        abs(score - r["decimal"]) < 1e-11 and ceiling < r["bounds"]["second_upper"],
        "Independent delay",
    )
    # An orthogonal second input with the same return can still mix.
    Q = null_space(f[None, :])
    vals, V = np.linalg.eigh(Q.T @ H @ Q)
    p = (score - vals[0]) / (vals[-1] - vals[0])
    need(0 < p < 1, "Interpolation")
    g = Q @ (np.sqrt(p) * V[:, -1] + np.sqrt(1 - p) * V[:, 0])
    pair = np.column_stack((f, g))
    mixed = pair.T @ H @ pair
    need(
        np.linalg.norm(pair.T @ pair - np.eye(2)) < 1e-11
        and abs(mixed[1, 1] - score) < 1e-11
        and abs(mixed[0, 1]) > score - ceiling,
        "Mixing",
    )
    # Independent copies. Verify the whole two-channel delay response.
    double = np.kron(np.eye(2), H)
    basis = np.kron(np.eye(2), f[:, None])
    need(
        np.linalg.norm(basis.T @ double @ basis - score * np.eye(2)) < 1e-11,
        "Two copies",
    )
    need(np.linalg.eigvalsh(double)[-2] > score, "Copy ceiling")
    # In one complex oscillator the phase-rotated input shares the same ray.
    need(abs(abs(np.vdot(f, 1j * f)) - 1) < 1e-11, "Phase")
    # The same test weighted by occupation rather than the electric energy.
    q = np.linalg.solve(sqrtm(nu).real, f)
    print(
        "Energy",
        score,
        "second",
        ceiling,
        "matched cross",
        mixed[0, 1],
        "occupation",
        q @ H @ q / (q @ q),
    )


if __name__ == "__main__":
    main()
