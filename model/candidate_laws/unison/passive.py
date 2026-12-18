"""Question 2a. A passive forecast from the shared repair journal."""

import base64
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np

from ..chime_v2.native_monitor import basis, estimate, peaks

HERE = Path(__file__).resolve().parent


def gain(log, faces, lo, hi):
    """Read each shared load change once, using only local records and addresses."""
    raw = zlib.decompress(base64.b64decode(log["records"]))
    assert sha256(raw).hexdigest() == log["records_sha256"]
    m = log["passes"]
    codes = (
        np.frombuffer(raw, dtype=np.uint8).reshape(len(faces), m * 3).astype(np.int16)
    )
    assert codes.max() <= 80 and 3 * m == log["comparisons_per_observer"]
    old = codes // 27
    new = codes // 3 % 3
    assert np.array_equal(old[:, 0], log["initial_loads"])
    assert np.array_equal(new[:, -1], log["final_loads"])
    assert np.array_equal(new[:, :-1], old[:, 1:])
    still_mixed = (new[:, 2::3].min(0) == 0) & (new[:, 2::3].max(0) == 2)
    assert still_mixed[:-1].all() and not still_mixed[-1]
    owners = {}
    for home, f in enumerate(faces):
        for left, right in zip(f, np.roll(f, 1)):
            owners.setdefault(tuple(sorted((left, right))), []).append(home)
    i, j = np.array([sorted(owners[edge]) for edge in sorted(owners)]).T

    def local(u, v):
        slot = [log["partners"][a].index(b) for a, b in zip(u, v)]
        return codes.reshape(len(faces), m, 3)[u, :, slot].T

    a, b, x, y = [local(i, j) // size % 3 for size in (27, 9, 3, 1)]
    assert np.array_equal(local(j, i), 27 * b + 9 * a + 3 * y + x)
    total = a + b
    assert lo.shape == hi.shape == total.shape and (lo != hi).all()
    assert np.array_equal(x, total // 2 + (total % 2) * (lo > hi))
    assert np.array_equal(x + y, total)
    left, right = np.asarray(sorted(owners)).T
    partners = np.asarray(log["partners"])
    last = (partners[i, 2] == j) & (partners[j, 2] == i)
    return x - a, (left, right, last, total % 2 == 1)


def terminal_signs(faces, info, lo, hi, rate, close):
    # Each included trial is identified before its two pointers are compared.
    left, right, last, odd = info
    area = np.bincount(faces.ravel()) / 6
    norm2 = 1 / area[left] + 1 / area[right]
    rate_edge = rate[:, left] / np.sqrt(area[left]) - rate[:, right] / np.sqrt(
        area[right]
    )
    shift = close - (lo + hi) / 2
    sign = np.sign(lo - hi)

    def score(mask):
        n = int(mask.sum())
        if not n:
            return None

        def single(obs):
            terms = 2 * sign * obs / norm2
            mean = terms[mask].mean()
            residual = ((terms - mean) * mask).sum(axis=1)
            return dict(mean=float(mean), pass_se=float(np.linalg.norm(residual) / n))

        return dict(contacts=n, rate=single(rate_edge), position=single(shift))

    return dict(edges=int(last.sum()), odd=score(last & odd), even=score(last & ~odd))


def drift(k, x, z, p, variance):
    mask = k < 6
    a = (np.sqrt(k) * (z - x) * p).sum(axis=0)[mask]
    b = (k * (p * p - variance / 2)).sum(axis=0)[mask]
    h = a.sum() / b.sum()
    groups, idx = np.unique(k[mask].round(8), return_inverse=True)
    err = np.bincount(idx, weights=a - h * b)
    return dict(
        h=float(h),
        shell_se=float(
            np.linalg.norm(err)
            * np.sqrt(len(groups) / (len(groups) - 1))
            / abs(b.sum())
        )
        if len(groups) > 1
        else None,
    )


def blind_transport(k, x, z, p, F, variance, h, lag):
    # Raw moment estimate within each held shell. Project out later signed gains
    # with no assumption about their coefficients or the homogeneous dynamics.
    m = len(x)
    rows = []
    for key in np.unique(k[k < 6].round(8)):
        mask = k.round(8) == key
        w = k[mask].mean()
        y = np.column_stack(
            [
                ((x[1 : m - lag + 1, mask] + z[: m - lag, mask]) / 2).ravel(),
                p[1 : m - lag + 1, mask].ravel(),
                z[lag:, mask].ravel(),
            ]
        )
        if lag > 1:
            future = np.column_stack(
                [
                    F[1 + step : m - lag + 1 + step, mask].ravel()
                    for step in range(1, lag)
                ]
            )
            coef, _, _, _ = np.linalg.lstsq(future, y, rcond=None)
            y -= future @ coef
        # Schur complement of the unprojected, noise-corrected normal
        # equations. Each of the original rows contributes one correction.
        G = y.T @ y / len(y)
        gram = G[:2, :2] - np.eye(2) * variance / 2
        least = float(np.linalg.eigvalsh(gram)[0])
        if least <= 0:
            raise ValueError(f"Unresolved moment matrix at k={key}, lag={lag}")
        b = float(np.linalg.solve(gram, G[:2, 2])[1] / np.sqrt(w))
        expected = np.sin(lag * 2 * np.arcsin(h * np.sqrt(w) / 2)) / np.sqrt(
            w * (1 - h * h * w / 4)
        )
        rows.append((float(w), least, b, float(expected)))
    _, lam, b, target = np.asarray(rows).T
    slope = (target @ b) / (target @ target)
    se = (
        np.linalg.norm(target * (b - slope * target))
        / (target @ target)
        * np.sqrt(len(rows) / (len(rows) - 1))
    )
    return dict(
        lag=lag,
        minimum_eigenvalue=float(lam.min()),
        slope=float(slope),
        shell_se=float(se),
        rms_error=float(np.sqrt(np.mean((b - target) ** 2))),
        zero_error=float(np.sqrt(np.mean(b * b))),
        columns=["k", "minimum_eigenvalue", "measured", "predicted"],
        rows=rows,
    )


def response(k, x, p, F, h):
    """Predict actual held raw positions and rates from signed gains alone."""
    d = h * np.sqrt(k)
    q = np.zeros_like(x)
    v = np.zeros_like(p)
    v[0] = F[0]
    for t in range(1, len(F)):
        q[t] = q[t - 1] + d * v[t - 1]
        v[t] = v[t - 1] - d * q[t] + F[t]

    def score(mask):
        num = (x * q + p * v).sum(axis=0)[mask]
        den = (q * q + v * v).sum(axis=0)[mask]
        if not den.sum():
            return None
        gain = num.sum() / den.sum()
        shells, labels = np.unique(k[mask].round(8), return_inverse=True)
        err = np.bincount(labels, weights=num - gain * den)
        count = len(shells)
        mse0 = np.mean((x * x + p * p)[:, mask])
        return dict(
            slope=float(gain),
            shell_se=float(
                np.linalg.norm(err) / den.sum() * np.sqrt(count / (count - 1))
            )
            if count > 1
            else None,
            actual_mse=float(np.mean(((x - q) ** 2 + (p - v) ** 2)[:, mask])),
            omitted_mse=float(mse0),
            reversed_mse=float(np.mean(((x + q) ** 2 + (p + v) ** 2)[:, mask])),
        )

    return score(k < 6)


def local_response(k, x, z, p, F, h):
    """Infer transfer of shared load changes to the rate on each held pass."""
    mask = k < 6
    known = F[1:, mask]
    change = np.diff(p[:, mask], axis=0)
    slope_term = np.sqrt(k[mask]) * (x[1:, mask] + z[:-1, mask]) / 2
    denominator = (known**2).sum()
    if not denominator:
        return None
    residual = change + h * slope_term
    coeff = float((residual * known).sum() / denominator)
    score = (known * (residual - coeff * known)).sum(axis=0)
    shells, labels = np.unique(k[mask].round(8), return_inverse=True)
    err = np.bincount(labels, weights=score)
    count = len(shells)
    return dict(
        coefficient=coeff,
        shell_se=float(np.linalg.norm(err) * np.sqrt(count / (count - 1)) / denominator)
        if count > 1
        else None,
        derivative_in_h=float((slope_term * known).sum() / denominator),
    )


def read(directory):
    home = directory / "home.json"
    tape = directory / "pass.npz"
    log = json.loads(home.read_text())
    faces = np.asarray(log["faces"])
    with np.load(tape, allow_pickle=False) as f:
        lo, hi, rate, close = (f[name] for name in ("lo", "hi", "rate", "close"))
    J, contacts = gain(log, faces, lo, hi)
    m = len(lo)
    opening = (lo + hi) / 2
    k, V, E = basis(faces)
    x, z, p = opening @ E, close @ E, rate @ V
    F = (J @ E) * np.sqrt(k)
    variance = float(np.mean((opening[1:] - close[:-1]) ** 2) / 2)
    independent = float(np.mean((lo - hi) ** 2) / 4)
    train = estimate(k, x, z, p, k >= 6, F)
    test = estimate(k, x, z, p, k < 6, F)
    h = train["h"]
    return dict(
        homes=len(faces),
        passes=m,
        sha256={src.name: sha256(src.read_bytes()).hexdigest() for src in (home, tape)},
        signed_changes=int(np.count_nonzero(J)),
        edge_noise_variance=variance,
        independent_noise_variance=independent,
        drift=drift(k, x, z, p, independent),
        terminal_signs=terminal_signs(faces, contacts, lo, hi, rate, close),
        blind_transport=[
            blind_transport(k, x, z, p, F, independent, h, r) for r in (1, 2, 4, 8, 16)
        ]
        if log["level"] == 3
        else None,
        train=train,
        test=test,
        spectra=peaks(k, x, z, p, h),
        transfer=local_response(k, x, z, p, F, h),
        forecast=response(k, x, p, F, h),
        forecast_lower=response(k, x, p, F, h - train["shell_se"]),
        forecast_upper=response(k, x, p, F, h + train["shell_se"]),
    )


def audit():
    return {str(level): read(HERE / "records" / str(level)) for level in range(4)}


if __name__ == "__main__":
    (HERE / "passive.json").write_text(
        json.dumps(audit(), allow_nan=False, indent=2) + "\n"
    )
