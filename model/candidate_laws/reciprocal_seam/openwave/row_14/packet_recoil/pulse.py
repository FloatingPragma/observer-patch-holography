"""Independent pulse meter for the single-link overlap and propagation check."""

from hashlib import sha256
import numpy as np

from ...row_13.contrast_floor.measure import spectrum
from ...row_13.uniform_release.measure import require

DIV = 10**10
DEGREE = 300


def weights():
    # Binomial power expansion at y=cos(theta)^2, corrected at y=1.
    coeff = np.zeros(DEGREE + 1)
    a = total = 1.0
    for m in range(1, DEGREE + 2):
        a *= (2 * m - 1) / (2 * m)
        j = np.arange(1, m + 1, dtype=float)
        b = 2 * a * np.cumprod((m - j + 1) / (m + j))
        if m <= DEGREE:
            coeff[:m] += a * b
            total += a
        else:
            coeff -= total * b
    require(total < 20 and sum(abs(coeff)) / 3 < 14, "Pulse truncation")
    return coeff / 3


def measure(c, targets):
    spectrum(c)
    C = c.C.astype(float)
    A = c.area.astype(float)
    m = C / np.sqrt(A)
    w, V = np.linalg.eigh(m.T @ m)
    require(abs(w[0]) < 1e-12 and w[1] > 1.1 and w[-1] < 9, "Modes")
    freq = np.sqrt(w[1:] * (1 - w[1:] / 36))
    D = (m @ V[:, 1:]) / np.sqrt(w[1:] * freq)
    K = D @ D.T
    E = np.eye(len(C))[:, targets]
    B = np.zeros((len(A), len(targets)))
    trace = []
    for t in range(2 * (DEGREE + 1) + 1):
        trace.append(np.rint(DIV * np.diag(E[targets])).astype("<i8"))
        B -= (C.T @ E) / (3 * A[:, None])
        E += C @ B / 3
    trace = np.array(trace)
    history = (trace[1::2] + trace[2::2]) / 2 - trace[0]
    cal = weights() @ history / DIV
    direct = np.diag(K)[targets]
    severe = (1 - 1.1 / 18) ** 2
    tail = severe ** (DEGREE + 1) * (1 / (1 - severe) + 20) / 3
    require(tail < 1e-15 and max(abs(cal - direct)) < 1.5e-9, "Pulse reconstruction")
    return (
        K,
        cal,
        {
            "division": DIV,
            "samples": len(trace),
            "initial": trace[:3].tolist(),
            "terminal": trace[-1].tolist(),
            "signed_counts_sha256": sha256(trace.tobytes()).hexdigest(),
            "analytic_tail_upper": 1e-15,
            "ideal_division_error_upper": 1.5e-9,
            "calibrated_costs": cal.tolist(),
            "max_direct_error": max(abs(cal - direct)),
        },
    )
