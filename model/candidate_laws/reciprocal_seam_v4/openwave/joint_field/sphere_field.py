"""Complete face moments on a short release under the separate joint proposal."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from . import sphere_input
from .vacuum import CHI, G, H, J, KAPPA, field, oscillator

STEPS = 4
CAP = 12
ARMS = ("sharp", "other", "strict", "plus", "mixed", "parked")


def coordinates(chart, seam):
    # x, pbar in the nonuniform modes. One unit of action in these coordinates.
    c = np.zeros((len(chart.seams), chart.faces))
    for j, face in enumerate(chart.curl):
        for i, sign in face.items():
            c[i, j] = sign
    s = np.sqrt(np.array(chart.areas, float))
    b = c / s
    values, axes = np.linalg.eigh(b.T @ b)
    assert abs(values[0]) < 1e-11 and values[1] > 0 and values[-1] * H**2 < 4
    k = values[1:]
    u = axes[:, 1:]
    nu = np.sqrt(k * (1 - H**2 * k / 4))
    phase = 1 - H**2 * k / 2 + 1j * H * nu
    sample = b[seam] @ u
    f = sample * np.sqrt(KAPPA / (2 * nu))
    powers = phase[:, None] ** np.arange(STEPS)
    frame, rows = np.linalg.qr(f[:, None] * powers)
    assert np.linalg.norm(frame @ rows - f[:, None] * powers) < 1e-11
    # The shifted word changes E by J on the active link, leaving raw flux intact.
    jump = J / np.sqrt(KAPPA) * sample / k
    transforms = []
    for t in range(STEPS + 1):
        a = (phase**t / np.sqrt(2 * nu))[:, None] * frame.conj()
        pair = np.vstack([a, 1j * nu[:, None] * a])
        transforms.append(
            np.column_stack([pair.real, pair.imag, np.r_[jump, -H * k * jump / 2]])
        )
    return dict(
        area=s * s,
        axes=u,
        eigenvalues=k,
        omega=nu,
        transform=np.stack(transforms),
        active_sample=sample,
        seams=np.array(chart.seams),
        active_index=seam,
        curl=c,
    ), rows.T


def measurements(cap):
    # Use cap+1 for measurements, including the raising term on the last sector.
    n = oscillator(STEPS, cap)[0]
    m, d, s, j, a = oscillator(STEPS, cap + 1)
    up = [
        coo_matrix((a[j == i], (d[j == i], s[j == i])), shape=(m, m)).tocsr()
        for i in range(STEPS)
    ]
    ops = [(z + z.T)[:, :n] for z in up] + [1j * (z - z.T)[:, :n] for z in up]

    def read(v):
        arms = np.stack(
            [
                v[:, :, 0],
                v[:, :, 1],
                (v[:, :, 0] - v[:, :, 1]) / np.sqrt(2),
                (v[:, :, 0] + v[:, :, 1]) / np.sqrt(2),
            ],
            axis=-1,
        )
        y = np.pad(arms, ((0, m - n), (0, 0), (0, 0)))
        tip = y.copy()
        tip[:, 0] = 0
        vectors = np.stack(
            [y, *[(op @ arms.reshape(n, -1)).reshape(y.shape) for op in ops], tip]
        )
        by_input = vectors.reshape(len(vectors), -1, 4).transpose(2, 1, 0)
        gram = (by_input.conj().transpose(0, 2, 1) @ by_input).real
        np.testing.assert_allclose(gram[:, 0, 0], 1, atol=1e-12, rtol=0)
        overlap = 2 * (arms[:, 0].conj() * arms[:, 1]).sum(axis=0).real
        return np.concatenate([gram, gram[:2].mean(axis=0, keepdims=True)]), np.r_[
            overlap, overlap[:2].mean()
        ]

    return read


def evolve(wave, mu, cap):
    n = oscillator(STEPS, cap)[0]
    v = np.zeros((n, 2, 2), complex)
    v[0] = np.eye(2)
    held = v.copy()
    ident = eye(n, format="csr")
    read = measurements(cap)
    reports = []
    for t in range(STEPS + 1):
        gram, sign = read(v)
        # Park the material in the mixed launch. Its field still evolves freely.
        g0 = read(held)[0][-1]
        reports.append((np.concatenate([gram, g0[None]]), np.r_[sign, 0.0]))
        if t == STEPS:
            break
        # Interaction picture. Free fields and all other material contacts factor.
        active = field(2 * J * CHI * wave[t], cap) + CHI * (J**2 + 2 * J * mu) * ident
        held[:, 1, 1] = expm_multiply(-1j * active, held[:, 1, 1])
        tip = active + G * ident
        gen = bmat([[G * ident, -G * ident], [-G * ident, tip]], format="csr")
        col = v.transpose(1, 0, 2).reshape(2 * n, -1)
        v = expm_multiply(-1j * gen, col).reshape(2, n, 2).transpose(1, 0, 2)
    second, sign = map(np.asarray, zip(*reports, strict=True))
    mean = second[:, :, 0, 1:]
    cov = second[:, :, 1:, 1:] - mean[..., None] * mean[..., None, :]
    reference = np.diag([1.0] * (2 * STEPS) + [0.0])
    return dict(
        arms=np.array(ARMS), mean=mean, cov_change=cov - reference, exchange=sign
    )


def face_factors(out, t):
    """Multiply these rows by mean or sandwich cov_change, then restore vacuum."""
    u = out["axes"]
    s = np.sqrt(out["area"])
    x, p = np.split(out["transform"][t], 2)
    return np.vstack(((u @ x) / s[:, None], (u @ p) * s[:, None]))


def field_energy(out):
    """H_eff above vacuum by mode, including displacement and covariance."""
    nu = out["omega"]
    result = []
    for t, transform in enumerate(out["transform"]):
        m = out["mean"][t]
        full = out["cov_change"][t] + m[..., None] * m[..., None, :]
        x, p = np.split(
            np.einsum("ij,ajk,ik->ai", transform, full, transform, optimize=True),
            2,
            axis=1,
        )
        result.append((x * nu**2 + p) / 2)
    return np.stack(result)


def export(mounted=False, cap=CAP):
    chart, link, base = sphere_input.prepare(mounted)
    seam = chart.index[link]
    out, wave = coordinates(chart, seam)
    np.testing.assert_allclose(base @ out["curl"], 0, atol=1e-11, rtol=0)
    out.update(evolve(wave, base[seam], cap))
    out.update(background=base, cutoff=cap)
    return out


def receipt(out):
    result = []
    energies = field_energy(out).sum(axis=2)
    for j, name in enumerate(ARMS):
        readings = []
        for t, mat in enumerate(out["transform"]):
            q, p = np.split(mat @ out["mean"][t, j], 2)
            displacement = np.sum(p * p + (q * out["omega"]) ** 2) / 2
            readings.append(
                dict(
                    count=t,
                    tip=float(out["mean"][t, j, -1]),
                    odd=float((1 - out["exchange"][t, j]) / 2),
                    excess=float(energies[t, j]),
                    displacement=float(displacement),
                )
            )
        result.append(dict(arm=name, readings=readings))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument(
        "--export", type=Path, help="New local .npz file for cap observers"
    )
    args = parser.parse_args()
    out = export(args.mounted)
    if args.export is not None:
        with args.export.open("xb") as stream:
            np.savez_compressed(stream, **out)
    print(
        json.dumps(
            dict(source=sphere_input.read(args.mounted), cutoff=CAP, arms=receipt(out)),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
