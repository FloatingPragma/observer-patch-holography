"""Conditional path-law comparison for every decision on a finite band of reports."""

import json
from pathlib import Path

import numpy as np

from . import continuum, observer, reader

H = 1 / 3
CUTS = (0.25, 0.5, 1.0)


def rotation(w):
    """Exact symmetric kick / drift / kick decomposition. Midpoint uses split units."""
    return -w * np.tan(H * w / 2), H * np.sinc(H * w / np.pi)


def path(k, s, y, p, z, drive, alternative):
    """Per pass and mode: forward KL, realized log ratio, realized source chi-square."""
    n = len(k)
    m = np.zeros((n, 4))
    # [true filter, true filter minus comparison filter]. Expectations over reports.
    mean = m.copy()
    C = np.zeros((n, 4, 4))
    V = np.tile(1.5 * np.eye(2), (2, n, 1, 1))
    identity = np.tile(np.eye(4), (n, 1, 1))
    total = np.zeros((n, 3))
    root = np.sqrt(k)
    source = (-H * k / 2, np.full(n, H))

    def transform(A):
        m[:] = (A @ m[..., None])[..., 0]
        mean[:] = (A @ mean[..., None])[..., 0]
        C[:] = A @ C @ A.swapaxes(1, 2)

    def step(i):
        j = 1 - i
        a, b = source[j], alternative[j]
        A = identity.copy()
        A[:, i, j] = a
        A[:, i + 2, j + 2] = b
        A[:, i + 2, j] = a - b
        transform(A)
        q = np.stack((a, b))[:, :, None]
        V[:, :, i, :] += q * V[:, :, j, :]
        V[:, :, :, i] += q * V[:, :, :, j]

    def observe(i, f, r, noise, recoil):
        # Scalar innovation e under the source, e+delta under the comparison.
        var = f * f * V[:, :, i, i] + noise
        S, U = var
        e = r - f * m[:, i]
        delta = f * m[:, i + 2]
        mismatch = f * f * (C[:, i + 2, i + 2] + mean[:, i + 2] ** 2)
        ratio = S / U - 1
        total[:, 0] += 0.5 * (ratio - np.log1p(ratio) + mismatch / U)
        total[:, 1] += 0.5 * (-np.log1p(ratio) + (e + delta) ** 2 / U - e**2 / S)
        total[:, 2] += e**2 / S
        gain = V[:, :, :, i] * (f / var)[:, :, None]
        V[:] -= var[:, :, None, None] * gain[:, :, :, None] * gain[:, :, None, :]
        V[:, :, 1 - i, 1 - i] += recoil
        A = identity.copy()
        A[:, 2:, i + 2] -= gain[1] * f[:, None]
        transform(A)
        b = np.concatenate((gain[0], gain[0] - gain[1]), axis=1)
        m[:] += e[:, None] * b
        C[:] += S[:, None, None] * b[:, :, None] * b[:, None, :]

    result = []
    for t in range(len(y)):
        observe(0, root, y[t], 1 / s, s * k / 4)
        step(1)
        m[:, 1] += drive[t]
        mean[:, 1] += drive[t]
        observe(1, np.ones(n), p[t], 0.5 / s, s / 2)
        step(0)
        observe(0, root, z[t], 1 / s, s * k / 4)
        step(1)
        result.append(total.copy())
    return np.array(result)


def panel(address, meshes):
    log, tape, _, receipt = observer.receive(address)
    other = observer.receive(address, len(log["faces"]) - 1)[-1]
    if receipt["active_sha256"] != other["active_sha256"]:
        raise ValueError("record mismatch")
    inp = reader.basis_inputs(log, tape, reader.verify(log, tape)[0])
    k = inp["k"][1:]
    n = int(np.sum(k < 1))
    out = dict(address=address, receipt=receipt, modes=n, rows=[])
    T = log["passes"]
    if not n or not T:
        return out
    k = k[:n]
    f = np.asarray(log["faces"])
    key = tuple(map(tuple, f))
    if key not in meshes:
        meshes[key] = [
            np.sqrt(1.5 * continuum.eigenvalues(f, n, subdivision))
            for subdivision in (1, 2)
        ]
    first, second = meshes[key]
    out.update(k=k.tolist(), single=first.tolist(), double=second.tolist())
    args = (
        k,
        inp["s"],
        inp["y"][:, :n],
        inp["p"][:, 1 : 1 + n],
        inp["z"][:, :n],
        inp["d"][:, :n],
    )
    alternatives = dict(
        wave=rotation(second), coarser=rotation(first), frozen=(0 * k, 0 * k)
    )
    curve = {name: path(*args, alt) for name, alt in alternatives.items()}
    for cut in CUTS:
        count = int(np.sum(k < cut))
        if count == 0:
            continue
        for t in sorted({i for i in (1, 8, 16, 32, 64, T) if i <= T}):
            row = dict(cut=cut, modes=count, passes=t, df=3 * t * count)
            for name, values in curve.items():
                cost, score, chi = values[t - 1, :count].sum(axis=0)
                row[name] = dict(
                    kl=float(cost),
                    tv_upper=min(1.0, float(np.sqrt(cost / 2))),
                    log_ratio=float(score),
                )
                row["source_chi2"] = float(chi)
            out["rows"].append(row)
    return out


def run():
    meshes = {}
    return [panel(a, meshes) for a in (0, 1, 2, 3, "repeat", "prospective")]


if __name__ == "__main__":
    data = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    for p in data:
        print(p["address"], p["modes"])
        for row in p["rows"]:
            if row["passes"] in (8, 32, p["receipt"]["last_repair"]):
                print(
                    row["cut"],
                    row["passes"],
                    *[
                        round(row[name][key], 5)
                        for name, key in (
                            ("wave", "kl"),
                            ("wave", "tv_upper"),
                            ("wave", "log_ratio"),
                            ("frozen", "log_ratio"),
                        )
                    ],
                )
