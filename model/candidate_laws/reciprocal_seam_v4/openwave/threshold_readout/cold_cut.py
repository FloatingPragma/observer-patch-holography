"""Recover the eight-cut cancellation from ordinary impulses at finite delays."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import hidden_cut as h, nine_scale as pulse

s = h.s
RUNS = (("N", 4, 0.0038, 16000), ("P", 5, 0.000137, 480000))
HELD = 17


def window(z, d, n):
    """Convex delay polynomial, evaluated only on the unit circle."""
    phase = np.angle(z) / 2
    q = np.arccos(np.clip(np.cos(phase) / np.sqrt(1 - (d / 2) ** 2), -1, 1))
    assert np.min(abs(1 - z)) > d
    return np.exp(1j * n * phase) * np.cos(n * q) / np.cosh(n * np.arctanh(d / 2))


def table(data):
    x, v, gates, slot, f, b, _ = data
    f, b = f[:, :8], b[:, :8]
    # Relative multipliers for fast evaluation of long finite sums.
    a = v * (0.5 + 0.151j)
    _, basis = eigh((a + a.conj().T).toarray(), driver="evd")
    y = v @ basis
    z = np.einsum("ij,ij->j", basis.conj(), y)
    z /= abs(z)
    assert np.linalg.norm(y - basis * z, axis=0).max() < 1e-9
    keep = abs(z - 1) > 1e-7
    assert sum(keep) == 1259
    b = basis[:, keep].conj().T @ b
    lam = z[keep]
    # Independent finite pulse test at slot 0 after 68 more matched counts.
    assert slot[3] == 0
    copies = x[:, None] * np.exp(
        1j * np.outer(f[:, 3], np.r_[pulse.THETA, -pulse.THETA])
    )
    for _ in range(HELD):
        for turn in gates:
            copies = turn @ copies
    means = f[:, 3] @ abs(copies) ** 2
    expected = -2 * np.imag((lam**HELD) @ abs(b[:, 3]) ** 2)
    assert abs((means[:9] - means[9:]) @ pulse.W - expected) < 1e-9
    return lam, b, np.rint(means * 1e10).astype(int).tolist()


def filter_sum(lam, b, w, d, n, hard=False):
    def power(z):
        stop = z**n if hard else window(z, d, n)
        return z * (1 - stop) / (1 - z)

    # Earlier sources at the same sweep give the prompt causal term.
    matrix = -2 * (b.conj().T @ b).imag * (h.SLOT[:, None] > h.SLOT)
    for sign, row, val in ((1, b, lam), (-1, b.conj(), lam.conj())):
        coeff = power(np.exp(-1j * w) * val)
        matrix = matrix + 1j * sign * (row.conj().T @ (coeff[:, None] * row))
    return (matrix + matrix.conj().T) / 2


def read(mounted=False):
    support = s.wiring(mounted)
    raw = Path(h.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert all(ref[k] == v for k, v in support.items())
    source = json.loads(Path(h.m.__file__).with_suffix(".json").read_bytes())
    assert all(source[k] == v for k, v in support.items())
    doc = dict(
        **support,
        hidden_cut_sha256=sha256(raw).hexdigest(),
        stop=HELD,
        mean_unit=10**10,
        eigen_unit=10**7,
    )
    for key, stock, d, n in RUNS:
        panel = ref[key]
        x = h.chart(stock, source[key]["phase"] / source["unit"], panel["square_cut"])
        lam, b, held = table(x)
        ends = []
        cold = []
        for side in (-1, 1):
            w = (panel["centre"] + side * ref["radius"]) / ref["unit"]
            mat = filter_sum(lam, b, w, d, n)
            ends.append(np.linalg.eigvalsh(mat))
            basic = filter_sum(lam, b, w, d, 5, True)
            cold.append(np.linalg.eigvalsh(basic))
        doc[key] = dict(
            chord_millionths=round(d * 1e6),
            max_lag=n,
            impulse=held,
            filtered=np.rint(np.array(ends) * 1e7).astype(int).tolist(),
            five=np.rint(np.array(cold) * 1e7).astype(int).tolist(),
        )
    return doc


verify = s.replay("N", "P")
if __name__ == "__main__":
    h.s.p.e.cli(read, __file__, verify=verify)
