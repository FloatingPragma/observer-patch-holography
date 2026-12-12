"""Ordinary activation and interval frequency from two-time magnetic records."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import expit

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.stress import (
    charge,
)

m, mesh = charge.source, charge.source.mesh
HERE = Path(__file__).resolve().parent


def shifts():
    """Action of the actual 37 contacts between two owner signs, including dressing."""
    edges, _, _, h, u, _ = charge.assembly()
    words, _ = m.price.component()
    index = {w: i for i, w in enumerate(words)}
    signs = np.array([1 if w[0] == m.band.k.r.LOWER else -1 for w in words])
    op = np.zeros((90, 90))
    for i, w in enumerate(words):
        for a, b in edges:
            swap = m.band.k.swap_term(w[a], w[b])
            q = list(w)
            q[a], q[b] = swap.left, swap.right
            j = index.get(tuple(q))
            if j is None or signs[i] == signs[j]:
                continue
            assert (a, b) == (0, 1) and abs(swap.flux) == 4
            op[i, j] = m.F
    m.band.close(op, h * signs[:, None] * signs[None, :] - h)
    energies, vec = np.linalg.eigh(u.T @ h @ u)
    response = -np.diag(vec.T @ u.T @ op @ u @ vec)
    ref = json.loads((charge.HERE / "readings.json").read_text())
    m.band.close(response, ref["inferred"])
    mix = ref["balanced"]["low_weight"]
    transfer = np.array([-mix, mix - 1, 1])
    delta = response @ transfer
    m.band.close(delta, energies @ transfer)
    return dict(gaps=np.diff(energies).tolist(), shifts=response.tolist(), D=delta)


def spectrum(n, bins):
    """Finite chart spectral sum deposited by cubic interpolation onto an FFT grid."""
    r = np.arange(n)
    f = 4 * np.sin(np.pi * r / n) ** 2
    out = np.zeros(bins)
    for i in np.array_split(r, max(1, n // 64)):
        lam = f[i, None] + f + f[(i[:, None] - r) % n]
        theta = 2 * np.arcsin(np.sqrt(lam) / 6)
        power = (1 - f[i, None] / 4) * np.sqrt(lam / (1 - lam / 36)) / (36 * n * n)
        x = theta * bins / (2 * np.pi)
        j = x.astype(int)
        u = x - j
        for k, weight in [
            (-1, -u * (u - 1) * (u - 2) / 6),
            (0, (u + 1) * (u - 1) * (u - 2) / 2),
            (1, -(u + 1) * u * (u - 2) / 2),
            (2, (u + 1) * u * (u - 1) / 6),
        ]:
            out += np.bincount(
                ((j + k) % bins).ravel(), (power * weight).ravel(), minlength=bins
            )
    return out


def pulses(R, T, width):
    L = R / mesh.C
    n = np.arange(T + 1)
    x = 1 + (n - T) / L
    keep = abs(x) < 1
    s = 2 * np.arctanh(x[keep])
    shape = np.sqrt(1 - x[keep] ** 2) * np.exp(-0.5 * (s / width) ** 2)
    activation = np.r_[0, np.cumsum(mesh.window(n[:-1] * mesh.C / 64))][keep]
    return n[keep], shape, np.stack([x[keep], activation / L, s / 2])


def read(spectrum, R, T, width):
    slots, f, hands = pulses(R, T, width)
    power = np.fft.fft(f, len(spectrum))
    # All times in the contiguous open interval. The common phase cancels.
    base = spectrum @ (abs(power) ** 2)
    slopes = []
    for hand in hands:
        change = np.fft.fft(1j * f * hand, len(spectrum))
        slopes.append(4 * (spectrum @ (power.conj() * change).real) / base)
    return dict(
        count=len(slots),
        power=base,
        ordinary=slopes[0],
        activation=slopes[1],
        interval=slopes[2],
    )


def continuum(width):
    # Positive-frequency magnetic power after the normalized interval map.
    def weight(x):
        return np.exp(-x * x) * (x * x / width**2 + 0.25) * expit(2 * np.pi * x / width)

    peak = quad(weight, -14, 14, epsabs=1e-12)[0]
    slope = quad(lambda x: 2 * width * x * weight(x), -14, 14, epsabs=1e-12)[0]
    return slope / peak


def data():
    out = dict(
        source=shifts(), limits={str(i): continuum(i) for i in (1, 2, 4, 8, 16, 64)}
    )
    for n, bins in [(1024, 2**16), (2048, 2**17)]:
        grid = spectrum(n, bins)
        out[str(n)] = {
            f"{r}/{t}/{s}": read(grid, r, t, s)
            for r in [42, 48, 55]
            for t in [334, 392]
            for s in [1, 2, 4]
        }
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        m.ruler.check(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified the same-drive charge phase, magnetic powers and interval slopes."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
