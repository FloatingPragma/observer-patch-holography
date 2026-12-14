"""Three local arrival channels and two phase references on the direct mark trains."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import hadamard
from scipy.sparse import csr_matrix

from . import direct_marks as d


OUT = Path(__file__).with_suffix(".json")
MODES = [371, 347]  # Increasing eigenvalue, index zero reserved for the constant.
PROBES = hadamard(64)[57:61].astype(float)
RIM = [32, 35, 36]
CLOCK = [36, 59, 71]
SITES = RIM + [59, 71, 82]
CUT = [98, 180]
EPS = 0.1


def mode_launch(g):
    """Each pair of signs drives two phases of one real trajectory."""
    i = np.array(MODES) - 1
    lam = g["eigenvalues"][i]
    w = np.arccos(1 - lam / 18)
    v = g["axes"][:, i] / np.sqrt(g["area"][:, None])
    v *= np.sign(v[36])
    p = g["area"][:, None] * v
    q = v * (1 / 6 - 3j * np.sin(w) / lam)
    return (
        w,
        EPS * (q.real @ PROBES[::2] + q.imag @ PROBES[1::2]),
        EPS * (p @ PROBES[::2]),
    )


def train(g, cut, source):
    """Every original mark plus the four orthogonal clock channels."""
    C = g["curl"]
    L = csr_matrix(C)
    L = (L.T @ L).tocsr()
    if cut:
        L -= csr_matrix(C[CUT].T @ C[CUT])
    w, q, p = mode_launch(g)
    p += (C[d.f.SEAMS].T @ np.asarray(source))[:, None]
    raw = [p[SITES].copy()]
    for n in range(33):
        if n in d.STARTS:
            i = d.LABELS.index((n, 0))
            q[d.NEAR] += EPS * d.SIGNS[i : i + 4]
        p -= L @ q / 3
        q += p / (3 * g["area"][:, None])
        raw.append(p[SITES].copy())
    raw = np.array(raw)
    marks = raw @ d.SIGNS.T / (64 * EPS)
    probe = raw[:, [SITES.index(i) for i in CLOCK]] @ PROBES.T / (64 * EPS)
    return w, raw, marks, probe[:, :, ::2] + 1j * probe[:, :, 1::2]


def firsts(marks):
    offsets = []
    for face in CLOCK[1:]:
        bank = []
        for n in d.STARTS:
            col = d.LABELS.index((n, d.NEAR.index(face)))
            a = marks[:, :3, col]
            t = np.argmax(abs(a) > d.THRESHOLD, axis=0)
            z = a[t, range(3)]
            assert np.min(z) > d.THRESHOLD + 1e-6
            assert np.max(abs(a[np.arange(len(a))[:, None] < t])) < 1e-12
            bank.append(np.stack([t - n, z]))
        np.testing.assert_allclose(
            bank, np.broadcast_to(bank[0], np.shape(bank)), atol=1e-12, rtol=0
        )
        offsets.append(
            dict(
                sender=face,
                first=bank[0][0].astype(int).tolist(),
                signed=bank[0][1].tolist(),
            )
        )
    return offsets


def panel(g, cut):
    w, blank, marks, z = train(g, cut, [0, 0])
    excess = []
    for s in (1, -1):
        rate = 0
        for common in (1, -1):
            _, raw, sig, phase = train(g, cut, [common, s * common])
            np.testing.assert_allclose(sig, marks, atol=1e-12, rtol=0)
            np.testing.assert_allclose(phase, z, atol=1e-12, rtol=0)
            rate += np.mean(raw[23, 2] ** 2 - blank[23, 2] ** 2) / 2
        excess.append(float(rate))
    nominal = z[0] * np.exp(1j * np.arange(34)[:, None, None] * w)
    if not cut:
        np.testing.assert_allclose(z, nominal, atol=1e-11, rtol=0)
        legacy = d.launch(
            csr_matrix(g["curl"].T @ g["curl"]),
            g["area"],
            d.NEAR,
            np.zeros(len(g["area"])),
        )
        np.testing.assert_allclose(
            marks[1:, [SITES.index(i) for i in d.NEAR]],
            legacy @ d.SIGNS.T / (64 * EPS),
            atol=1e-12,
            rtol=0,
        )
    residual = np.angle(z[:5] / nominal[:5])
    return dict(
        arrivals=firsts(marks),
        excess_square_23=excess,
        signed_amplitudes=z[0].real.tolist(),
        min_radius_0_to_4=float(abs(z[:5]).min()),
        phase_residual_4=residual[4].tolist(),
        max_residual_step_0_to_4=float(abs(np.diff(residual, axis=0)).max()),
        apparent_count_change_4=(residual[4] / w).tolist(),
    )


def run():
    src, g, *_ = d.b.cap_mix.chart_data()
    data = d.OUT.read_bytes()
    rec = json.loads(data)
    assert rec["source"] == src
    assert rec["groups"]["near"]["owners"] == [73, 148, 213, 193]
    assert np.all(
        np.flatnonzero(np.any(g["curl"][(g["seams"] == 73).any(axis=1)], axis=0)) == RIM
    )
    assert np.array_equal(np.flatnonzero(g["curl"][:, 30] * g["curl"][:, 32]), CUT)
    return dict(
        source=src,
        direct_marks_sha256=sha256(data).hexdigest(),
        faces_at_73=RIM,
        phase_faces=CLOCK,
        modes=MODES,
        phase_per_record=mode_launch(g)[0].tolist(),
        native=panel(g, False),
        disabled_springs=CUT,
        control=panel(g, True),
        physical_bearing=None,
        proper_clock_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
