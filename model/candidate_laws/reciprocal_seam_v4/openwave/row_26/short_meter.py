"""Short coherent single-holder action meters for steady mixtures."""

import json
from pathlib import Path
import numpy as np

from . import guide_balance as g

OUT = Path(__file__).with_suffix(".json")
P = np.polynomial.polynomial
SCALE = 10**12
TIMES = (4, 5, 6, 5, 4, 4, 4)


def gram(site):
    """K such that a local history 1,z,...,z^d scores h^*K h."""
    omega, modes, _ = g.still_map()
    omega = omega[1:]
    z = np.exp(-1j * omega)
    y = omega / modes[1:, site, site].real / np.abs(1 - z) ** 2
    d = TIMES[site]
    if d == 4:
        x = 1 / np.tan(omega / 2)
        mat = np.vander(x, 7, increasing=True) / (1 + x * x)[:, None] ** 3
        poly = np.r_[np.linalg.solve(mat[:, :6], y - 32 * mat[:, 6]), 32]
        # P(x)=(1,x,...,x³)^T M (1,x,...,x³). The interval test proves M>0.
        cross = np.diag(poly[1::2], 1) / 2
        m = np.diag(poly[::2]) + cross + cross.T
        rows = (
            np.stack(
                [
                    P.polymul(P.polypow([1, -1], 4 - j), P.polypow([1j, 1j], j))
                    for j in range(4)
                ]
            )
            / 8
        )
        return rows.conj().T @ m @ rows
    poly = np.stack([P.polyfromroots(np.delete(z, i)) for i in range(6)])
    w = np.sqrt(y) / np.abs([P.polyval(a, p) for a, p in zip(z, poly, strict=True)])
    c = w.astype(complex)
    if d == 5:
        a, b = w[1:3]
        t = w[[0, 3, 4, 5]].sum()
        alpha = (b * b - a * a - t * t) / (2 * t)
        c[1] = alpha + 1j * np.sqrt(a * a - alpha * alpha)
        c[2] = -t - c[1]
    else:
        c[2] *= -1
    # For d=5 the omitted leading coefficient vanishes by construction.
    h = P.polymul([1, -1], (c @ poly)[:d])
    return np.outer(h.conj(), h)


def trial(site):
    f = g.a.F
    n = 1 + TIMES[site]
    raw = np.stack([np.linalg.matrix_power(f, m)[site] for m in range(n)])
    lower = np.array(
        [[raw[i - j, site] if i >= j else 0 for j in range(n)] for i in range(n)]
    )
    memory = lower.conj().T @ gram(site) @ lower
    scale = memory.trace().real
    # Direct survival path actually taking each local tap.
    live = np.eye(7, dtype=complex)
    rows = []
    for _ in range(n):
        rows.append(live[site].copy())
        live[site] = 0
        live = f @ live
    return np.stack(rows), memory / scale, scale


def report():
    omega, modes, _ = g.still_map()
    records = {}
    for site, name in enumerate(g.ALL):
        taps, click, scale = trial(site)
        yes = g.read(modes, taps.conj().T @ click @ taps)
        erased = g.read(modes, taps.conj().T @ np.diag(click.diagonal()) @ taps)
        records[name] = dict(
            stops=[5 + 4 * m for m in range(len(taps))],
            gain=round(float(scale), 6),
            yes=np.rint(SCALE * yes).astype(int).tolist(),
            early_quiet=round(SCALE * erased[0]),
        )
    return dict(
        manifest_sha256=g.a.DATA["manifest_sha256"],
        scale=SCALE,
        unit="relative radians per sweep",
        omega=np.rint(SCALE * omega).astype(int).tolist(),
        meaning="yes and early_quiet are per trial, scaled. gain is unscaled.",
        records=records,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
