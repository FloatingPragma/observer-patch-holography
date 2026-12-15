"""Supplied four-oscillator test of a two-sided variation for RimBalance.

With [q_i,p_j]=iδ_ij and quadratures in (q,p) order let φ_i=q_i/√w_i
and π_i=p_i/√w_i. The weighted unit mode e_i=√w_i f_i defines
X=e·q and P=e·p. The last oscillator represents a rim readout.
"""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

OUT = Path(__file__).with_suffix(".json")
WEIGHTS = np.array([1, 2, 3, 1]) / 7
F = np.sqrt(7 / 6) * np.array([1, -1, 1, 0])
E = np.sqrt(WEIGHTS) * F
A = np.outer(E, E)
IDENTITY = np.eye(4)
Z = np.zeros_like(IDENTITY)
FORM = np.block([[Z, IDENTITY], [-IDENTITY, Z]])
STEP = 1 / 8


def thermal():
    """Reference exp(−K)/Tr exp(−K), K=(qᵀLq + pᵀp)/2."""
    links = np.diff(IDENTITY, axis=0)
    stiffness = IDENTITY + links.T @ links / 2
    spectrum, modes = np.linalg.eigh(stiffness)
    omega = np.sqrt(spectrum)
    nu = 0.5 / np.tanh(omega / 2)
    var_q = (modes * (nu / omega)) @ modes.T
    var_p = (modes * (nu * omega)) @ modes.T
    return block_diag(stiffness, IDENTITY), block_diag(var_q, var_p)


def squeeze(t, with_momentum=True):
    return block_diag(
        IDENTITY + np.expm1(t) * A,
        IDENTITY + np.expm1(-t) * A if with_momentum else IDENTITY,
    )


def entropy(sigma):
    # Positive eigenvalues of iΩσ are the symplectic eigenvalues.
    vals = np.linalg.eigvals(1j * FORM @ sigma)
    assert np.max(abs(vals.imag)) < 1e-12
    n = np.sort(vals.real)[4:] - 0.5
    assert min(n) > 0
    return float(((1 + n) * np.log1p(n) - n * np.log(n)).sum())


def shifts(delta, k):
    field = np.diag(delta)[:4] / WEIGHTS
    return dict(
        phi_squared=field,
        integrated=WEIGHTS @ field,
        rim=field[-1],
        modular=np.trace(k @ delta) / 2,
    )


def report():
    k, sigma = thermal()
    tangent = block_diag(A, -A)
    first = shifts(tangent @ sigma + sigma @ tangent.T, k)
    x = E @ sigma[:4, :4] @ E
    values = []
    for t in (-STEP, STEP):
        u = squeeze(t)
        changed = u @ sigma @ u.T
        values.append(dict(t=t, entropy=entropy(changed), **shifts(changed - sigma, k)))
    bad = squeeze(STEP, False)
    # Omitting momentum is not a unitary. Only compare the formal
    # quadrature response and the error in [X,P]/i.
    wrong = block_diag(A, Z)
    invalid = shifts(wrong @ sigma + sigma @ wrong.T, k)
    record = dict(
        scope="Supplied canonical oscillator algebra. No physical area, v4 or gravity measurement.",
        weights=WEIGHTS,
        f=F,
        entropy=entropy(sigma),
        X_squared=x,
        slopes=first,
        finite=values,
        momentum_omitted=dict(
            modular_slope=invalid["modular"],
            commutator_error=E @ (bad @ FORM @ bad.T - FORM)[:4, 4:] @ E,
        ),
    )

    def clean(v):
        if isinstance(v, dict):
            return {key: clean(item) for key, item in v.items()}
        if isinstance(v, (list, np.ndarray)):
            return [clean(item) for item in v]
        return v if isinstance(v, str) else round(float(v), 11) + 0.0

    return clean(record)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
