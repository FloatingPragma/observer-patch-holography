"""Surface-step test on one receiver's electric readings. Only delivered columns enter."""

import json
import numpy as np
from scipy.fft import dst
from scipy.stats import chi2
from ..seat_stress.forecast import circuits, arrangements
from . import settle

ALPHA = 0.01 / 144


def test(value, df, **extra):
    tail = float(chi2.sf(value, df))
    return dict(chi2=float(value), df=int(df), tail=tail, reject=tail < ALPHA, **extra)


def drive(j):
    return np.diff(j, axis=0, prepend=np.zeros_like(j[:1]))


def particular(f, a):
    """One particular solution. Free initial conditions remove the first two choices."""
    response = np.zeros_like(f)
    for i in range(1, len(f) - 1):
        response[i + 1] = (2 - a) * response[i] - response[i - 1] + f[i]
    return response


def fixed(y, f, a, g):
    n, width = y.shape
    initial = np.zeros((n, 2))
    initial[:2] = np.eye(2)
    for i in range(1, n - 1):
        initial[i + 1] = (2 - a) * initial[i] - initial[i - 1]
    basis = np.linalg.qr(initial)[0]

    def remove(x):
        return (x - basis @ (basis.T @ x)).ravel()

    obs = remove(y)
    pred = remove(particular(f, a))
    df = (n - 2) * width
    if g is None:
        if np.linalg.norm(pred) < 1e-10:
            raise ValueError("unidentifiable gain")
        g = float(pred @ obs / (pred @ pred))
        df -= 1
    diff = obs - g * pred
    return test(diff @ diff / 3, df, gain=g)


def sine(x):
    return dst(x, type=1, norm="ortho", axis=0)


def spectrum(n):
    return 4 * np.sin(np.arange(1, n + 1) * np.pi / (2 * (n + 1))) ** 2


def balance(y, j, t, c, p):
    # No fitted inputs. Compare openings t and t+1 with the intervening gain
    # and independently noisy oriented imaginary traces.
    weight = 6 / np.abs(c).sum(1)
    kick = (weight[:, None] * c) @ p / 3
    imag = (2 * t["rate"][:-1, :, 1] - 3 * t["rate"][:-1, :, 3]) / 5
    delta = np.diff(y, axis=0) - j[:-1] + imag @ kick
    noise, rotation = np.linalg.eigh(kick.T @ kick * (3 * 13 / 25))
    variance = 3 * spectrum(len(delta))[:, None] + noise
    return test(np.sum(sine(delta @ rotation) ** 2 / variance), delta.size)


def relax(mu, obs, force, tips, centres, radius):
    # Work in blocks of frequencies. Weight by max |a-mu| on each bin.
    offset = centres[:, None] - mu[None, :]
    d = np.abs(offset) + radius
    blocks = np.stack(
        [
            offset[:, :, None] * obs,
            np.broadcast_to(obs, (*d.shape, obs.shape[1])),
            np.broadcast_to(force, (*d.shape, force.shape[1])),
        ],
        axis=2,
    )
    blocks /= d[:, :, None, None]
    # Remove arbitrary endpoint values independently on each component.
    u = np.linalg.qr(tips / d[:, :, None])[0]
    mat = blocks.reshape(len(d), len(mu), -1)
    mat = mat - u @ (u.transpose(0, 2, 1) @ mat)
    r, y, f = (
        mat.reshape(len(d), len(mu), 3, -1).transpose(2, 0, 1, 3).reshape(3, len(d), -1)
    )

    def dot(x, y):
        return np.einsum("ij,ij->i", x, y)

    norm = dot(f, f)
    if min(norm) < 1e-15:
        raise ValueError("singular drive")

    def remove(x):
        return x - f * (dot(x, f) / norm)[:, None]

    r, y = remove(r), remove(y)
    step = np.clip(-dot(r, y) / dot(y, y), -radius, radius)
    residual = r + step[:, None] * y
    return dot(residual, residual) / 3


def cover(y, f, bins=2048, alpha=ALPHA):
    n = len(y)
    mu = spectrum(n)
    obs = sine(y)
    force = sine(f)
    tips = sine(np.eye(n)[:, [0, -1]])
    radius = 2 / bins
    centres = (2 * np.arange(bins) + 1) * radius
    bounds = np.concatenate(
        [
            relax(mu, obs, force, tips, centres[i : i + 64], radius)
            for i in range(0, bins, 64)
        ]
    )
    if not np.isfinite(bounds).all():
        raise ValueError("invalid bounds")
    limit = chi2.isf(alpha, y.size)
    # Refining a valid lower bound on an entire interval does not change
    # the hypothesis or test threshold. Preserve the coarse result.
    initial_min = float(bounds.min())
    possible = np.flatnonzero(bounds <= limit + 1e-6)
    first = len(possible)
    if 0 < first <= 128:
        subdivision = 32
        half = radius / subdivision
        for i in possible:
            fine = centres[i] - radius + (2 * np.arange(subdivision) + 1) * half
            tighter = relax(mu, obs, force, tips, fine, half)
            if not np.isfinite(tighter).all():
                raise ValueError("bad refinement")
            bounds[i] = max(bounds[i], float(tighter.min()))
    # Report entire coarse bins if even one fine bin survives.
    possible = np.flatnonzero(bounds <= limit + 1e-6)
    intervals = []
    if len(possible):
        for run in np.split(possible, np.where(np.diff(possible) != 1)[0] + 1):
            intervals.append(
                [float(centres[run[0]] - radius), float(centres[run[-1]] + radius)]
            )
    ans = test(
        bounds.min(),
        y.size,
        bins=bins,
        threshold=float(limit),
        surviving=intervals,
        initial_min=initial_min,
        initial_count=first,
        split=32 if 0 < first <= 128 else 1,
    )
    ans["reject"] = not intervals
    return ans


def bands(c):
    for kind, b in [
        ("paper", c),
        ("weighted", np.sqrt(6 / np.abs(c).sum(1))[:, None] * c),
    ]:
        values, v = np.linalg.eigh(b @ b.T)
        for i, rank in [(1, 3), (4, 5)]:
            val = values[i]
            same = np.abs(values - val) < 1e-9
            if sum(same) != rank:
                raise ValueError("angular multiplicity")
            p = b.T @ v[:, same] / np.sqrt(val)
            np.testing.assert_allclose(p.T @ p, np.eye(rank), atol=1e-12)
            yield kind, rank, float(val), p


def one(h, t):
    mesh, _, _, a, _, x = arrangements(h, t["lab"])
    c = circuits(mesh)[1]
    complete = []
    if h["passes"] >= 8:
        for kind, rank, val, p in bands(c):
            j = (x - a) @ p
            y = ((t["lo"] + t["hi"]) / 2) @ p
            f = drive(j)
            complete.append(
                dict(
                    kind=kind,
                    rank=rank,
                    eigenvalue=val,
                    fixed=fixed(y, f, val / 9, 1),
                    free_gain=fixed(y, f, val / 9, None),
                    no_input=fixed(y, f, val / 9, 0),
                    no_force=fixed(y, f, 0, 1),
                    balance=balance(y, j, t, c, p),
                    free_wave=cover(y, f),
                )
            )
    return dict(writes=h["passes"], bands=complete)


def report():
    return {k: one(h, t) for k, h, t in settle.records()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
