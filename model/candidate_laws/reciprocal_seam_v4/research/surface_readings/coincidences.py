"""Four-insertion response of v4, without using a Gaussian closure on one guide."""

from pathlib import Path
import json
import sys
import numpy as np
from scipy.linalg import toeplitz

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[4]))
from model.candidate_laws.reciprocal_seam_v4 import dynamics as native  # noqa: E402
from model.candidate_laws.reciprocal_seam_v4.research.carrier_motion import (  # noqa: E402
    guide_wien as gw,
    cut_clock,
)

pin = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
assert gw.digest(gw.MAN) == pin

E, D = gw.signs()
W = E * D
profiles = [
    np.array([1.0, 1.0, 0.0, 0.0]) / np.sqrt(2),
    np.array([1.0, 1.0, -1.0, -1.0]) / 2,
]


def advance(z, back):
    # One mark is a vector. Two distinct marks occupy upper triangle
    # mirrored into lower triangle. A doubly occupied active bond is fixed.
    size = z.shape[-1]
    g = native.RATE * (-1 if back else 1)
    u = (1 + np.exp(-2j * g)) / 2
    v = 1 - u
    for j in [1, 0] if back else [0, 1]:
        a = np.arange(j, size - 1, 2)
        b = a + 1
        if z.ndim == 2:  # one mark per batch row
            z[:, a], z[:, b] = u * z[:, a] + v * z[:, b], v * z[:, a] + u * z[:, b]
            continue
        same = z[:, a, b].copy()
        z[:, a, :], z[:, b, :] = (
            u * z[:, a, :] + v * z[:, b, :],
            v * z[:, a, :] + u * z[:, b, :],
        )
        z[:, :, a], z[:, :, b] = (
            u * z[:, :, a] + v * z[:, :, b],
            v * z[:, :, a] + u * z[:, :, b],
        )
        z[:, a, a] = z[:, b, b] = 0
        z[:, a, b] = z[:, b, a] = same
    return z


def insertions(n, profile):
    # U^{-i} X(profile) U^{i-j} X(profile) |blank>. The total walk radius
    # is at most 4(n-1) taps. Keep the original even endpoint parity.
    pad = 4 * (n - 1)
    size = 2 * pad + 4
    f = np.pad(profile, (pad, pad))
    launched = f.astype(complex)[None, :]
    psi = {0: launched.copy()[0]}
    for sgn in [-1, 1]:
        z = launched.copy()
        for lag in range(1, n):
            advance(z, sgn < 0)
            psi[sgn * lag] = z.copy()[0]
    rr, cc = np.triu_indices(size, 1)
    result = []
    for i in range(n):
        moving = np.stack([psi[i - j] for j in range(n)])
        vac = moving @ f
        marking = (
            moving[:, :, None] * f[None, None, :]
            + moving[:, None, :] * f[None, :, None]
        )
        marking[:, np.arange(size), np.arange(size)] = 0
        for _ in range(i):
            advance(marking, True)
        result.append(np.c_[vac, marking[:, rr, cc]])
    return np.vstack(result)


def gram(rows):
    return rows.conj() @ rows.T


def line(n):
    clock = cut_clock.Clock(W, n)
    levels = clock.log
    # Low-order line nearest one, using a fixed rule on every window.
    i = min(np.flatnonzero(levels > 0), key=lambda k: abs(levels[k] - 1))
    f = clock.u[:, i]
    C = toeplitz(W[:n])
    power = float(np.vdot(f, C @ f).real)
    reverse = float(np.vdot(f.conj(), C @ f.conj()).real)
    anomalous = abs(f @ C @ f)
    assert power < reverse and anomalous < 1e-12
    assert abs(np.log(reverse / power) - levels[i]) < 1e-12
    return f, levels[i], power, reverse, anomalous


def evaluate(n):
    a, b = [insertions(n, profile) for profile in profiles]
    assert abs(a[:, 0].reshape(n, n) - toeplitz(E[:n])).max() < 1e-12
    assert abs(b[:, 0].reshape(n, n) - toeplitz(D[:n])).max() < 1e-12
    # Resolve sectors by number of created marks on the two separate paths.
    parts = {}
    seg = [slice(0, 1), slice(1, None)]
    for x in [0, 1]:
        for y in [0, 1]:
            parts[str(2 * x) + str(2 * y)] = gram(a[:, seg[x]]) * gram(b[:, seg[y]])
    full = sum(parts.values())
    assert abs(full[0, 0] - 5) < 1e-12
    f, level, power, rev, anomalous = line(n)

    def read(q, m):
        g = np.outer(q, q).ravel()
        piece = {
            k: max(0.0, float(np.vdot(g, data @ g).real / m**2))
            for k, data in parts.items()
        }
        return piece

    piece = read(f, power)
    single = sum(piece.values())
    blocked = (anomalous / power) ** 2
    collective = 2 + blocked
    rows = {
        j: dict(
            ordinary=collective + (single - collective) / j,
            blocked=collective + (blocked - collective) / j,
        )
        for j in [1, 2, 4, 8, 16, 32, 64, 128, 256, 1024]
    }
    return dict(
        samples=n,
        modular_frequency=level,
        mode=[[z.real, z.imag] for z in f],
        power=power,
        reverse=rev,
        anomalous=anomalous,
        occupation_if_canonical=power / (rev - power),
        g2_single=single,
        g2_parts=piece,
        reverse_g2=sum(read(f.conj(), rev).values()),
        g2_blocked=blocked,
        g2_limit=collective,
        mixed=rows,
        norm_fourth=np.linalg.norm(full, 2),
    )


def main():
    rows = [evaluate(n) for n in [2, 4, 8, 12]]
    r = dict(manifest=pin, order_sha=gw.digest(gw.SOURCE), observations=rows)
    (here / "coincidences.json").write_text(json.dumps(r, indent=1) + "\n")
    for x in rows:
        print(
            x["samples"],
            x["modular_frequency"],
            x["power"],
            x["g2_single"],
            x["reverse_g2"],
            x["g2_parts"],
        )


if __name__ == "__main__":
    main()
