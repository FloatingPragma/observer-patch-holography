"""Prospective coherent emission, separately from the measured Accord records."""

import json
import numpy as np
from math import pi
from .runner import gates, sector
from .memory import directions, instrument, reduce, assess, HERE


def main():
    # Four targets. The two spin-zero copies must also be checked.
    U = gates()
    S = U[:, 1].reshape(-1, 32) / np.sqrt(12)
    F = U[:, 0].reshape(-1, 32) / np.sqrt(12)
    E = S.conj().T @ S
    np.testing.assert_allclose(E + F.conj().T @ F, np.eye(32), atol=1e-13)
    both = E @ E
    rows = []
    projection = np.zeros((32, 32))
    for j in (1, 2):
        M, err, single = reduce(U, j)
        p = M[1].sum(axis=1)
        for h in (0, 1):
            P = sector(j, bool(h))[0]
            projection += P
            assert np.linalg.norm(E @ P - p[h] * P) < 1e-12
            assert np.linalg.norm(both @ P - p[h] ** 2 * P) < 1e-12
        rows.append(
            dict(
                j=j,
                mark=p.tolist(),
                emission=(p**2).tolist(),
                gap_if_unresolved=(np.ptp(p) ** 2 / 4),
                single_axis_residual=single,
            )
        )
    singlet = np.eye(32) - projection
    p0 = float(np.trace(E @ singlet).real / np.trace(singlet))
    assert np.linalg.norm(E @ singlet - p0 * singlet) < 1e-12
    # Distinct alternatives vs. distinct weights. Extremize on ALL inputs.
    mins = {
        y: float(np.min(np.linalg.svd(U[:, k], compute_uv=False)) ** 2)
        for k, y in enumerate(["wait", "tick"])
    }
    assert min(mins.values()) > 0.01
    # First-order calibration cannot substitute for the finite setting.
    # Long words were explored after the short-window test.
    long = []
    for g in (1 / 16, 1 / 32):
        L = int(round(1 / g**2))
        T = 2 * pi * L
        W = instrument(4, g, directions(), T)
        for j in (1, 2):
            M, err, _ = reduce(W, j)
            long.append(dict(j=j, g=g, cycles=L, residual=err, **assess(M)))
    return dict(uniform_minimum=mins, spin_zero=p0, charges=rows, long_words=long)


if __name__ == "__main__":
    d = main()
    print(d["uniform_minimum"], d["charges"])
    HERE.joinpath("emission.json").write_text(
        json.dumps(d, indent=2, allow_nan=False) + "\n"
    )
