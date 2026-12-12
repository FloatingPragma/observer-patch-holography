"""Interior, commuting exterior and their joint record for a two-face pulse."""

import argparse
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
POWER = 4


def lattice(n):
    # Put the pulse on faces (0,0) and (1,0).
    t = np.arange(n) * np.pi / n
    lam = 4 * (
        np.sin(t[:, None]) ** 2
        + np.sin(t[None, :]) ** 2
        + np.sin(t[:, None] - t[None, :]) ** 2
    )
    om = np.sqrt(lam * (1 - lam / 36))
    inv = np.divide(1, om, where=lam > 0, out=np.zeros_like(lam))
    # Three samples, at -1,0,1 in a support of half width 2.
    r = 0.75**POWER
    d = (1 + 2 * r * (1 - lam / 18)) * (1 + np.exp(-2j * t[:, None])) / np.sqrt(2)
    displacement = lam * d / 18
    spectral = abs(d) ** 2
    ceiling = np.mean(spectral * lam * inv) / 18
    fields = [lam * inv / 36, lam * om / 36, lam / 18, displacement, d]
    return [np.fft.ifft2(a).real for a in fields], ceiling


def measured(fields, sites):
    # After orthogonalizing the commutator the X and P covariances are
    # independent. For the displaced thermal modes only P changes.
    X, P, G, delta, _ = fields
    pair = tuple((sites[:, None] - sites[None, :]).transpose(2, 0, 1))
    d = delta[tuple(sites.T)]
    S = np.linalg.solve(G[pair], np.linalg.cholesky(X[pair]))
    squares, V = np.linalg.eigh(S.T @ P[pair] @ S)
    nu = np.sqrt(squares)
    assert np.min(nu) > 0.5
    modal = V.T @ (S.T @ d)
    entropy = (np.log1p(1 / (nu - 0.5)) / nu) @ (modal**2) / 2
    return dict(
        modes=len(d),
        P=d @ np.linalg.solve(P[pair], d) / 2,
        canonical=entropy,
        min_occupation=min(nu) - 0.5,
    )


def compare(n):
    fields, upper = lattice(n)
    _, _, _, delta, d = fields
    x = np.arange(n)
    x = (x + n // 2) % n - n // 2
    a, b = np.meshgrid(x, x, indexing="ij")
    distance = np.minimum.reduce(
        [np.maximum.reduce([abs(a - i), abs(b), abs(a + b - i)]) for i in (0, 1)]
    )
    inner = distance <= 1
    assert np.max(abs(d[~inner])) < 1e-15
    assert np.max(abs(delta[distance > 2])) < 1e-15
    base = measured(fields, np.argwhere(inner))
    readings = []
    for end in [3, 4]:
        ext = (distance >= 3) & (distance <= end)
        joint = measured(fields, np.argwhere(inner | ext))
        readings.append(
            dict(joint=joint, loss={k: joint[k] - base[k] for k in ("P", "canonical")})
        )
    norm = (d * d).sum()
    stiffness = 18 * (d * delta).sum()
    return dict(
        side=n,
        norm=norm,
        stiffness=stiffness,
        upper_ratio=3 * np.sqrt(norm / stiffness),
        all_P=upper,
        interior=base,
        rims=readings,
    )


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--verify", action="store_true")
    path = HERE / "spatial.json"
    rows = [compare(k) for k in (128, 256)]
    if args.parse_args().verify:
        from ....groups.release import verify

        verify(rows, json.loads(path.read_text()))
    else:
        path.write_text(json.dumps(rows, indent=2) + "\n")
