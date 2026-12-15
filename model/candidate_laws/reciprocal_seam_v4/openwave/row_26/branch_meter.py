"""Resolve a stationary change invisible to any isolated one-stop branch."""

from pathlib import Path
import json
import numpy as np

from . import rim_clock as r
from . import edge_work as ew

OUT = Path(__file__).with_suffix(".json")
F = r.g.a.F
Z_COEFF = (-60, 3, -97, 64, 0, -8, 24)
SCALE = 10**11
BRANCHES = ("ABF", "C", "DEG")


def basis():
    seq = [np.eye(7)]
    for m in range(1, 4):
        f = np.linalg.matrix_power(F, m)
        seq.extend([(f + f.conj().T) / 2, (f - f.conj().T) / (2j)])
    return np.stack(seq)


Z = np.einsum("k,kij->ij", Z_COEFF, basis())


def reading(states, word):
    """Marked occupation or odd price from shared randomized signs."""
    i = r.g.ALL.index(word[0])
    if len(word) == 1:
        return states[..., i, i].real
    j = r.g.ALL.index(word[1])
    return (states[..., i, i].real + states[..., j, j].real) / 2 - states[
        ..., i, j
    ].real


def shots(states):
    return np.stack(
        [np.trace(states, axis1=-2, axis2=-1).real]
        + [reading(states, h) for h in ("A", "B", "AB", "AF", "BF", "BC")]
    )


def one_site(site, m, phase):
    # Local phase written at five and a single mark reading m sweeps later.
    w = np.linalg.matrix_power(F, m)[site].copy()
    w[site] *= phase
    return float((w @ Z @ w.conj()).real / 7)


def extract(site, n):
    """Take the mark out locally into a new blank after each full sweep.
    Initial read at five. Every prior extraction acts on the surviving guide.
    """
    residual = np.eye(7, dtype=complex)
    rows = []
    for _ in range(n):
        rows.append(residual[site].copy())
        residual[site] = 0
        residual = F @ residual
    return np.stack(rows), residual


def decoder(rows, gain):
    """Recover all seven components with uniform probability gain."""
    return np.sqrt(gain) * np.linalg.solve(rows.conj().T @ rows, rows.conj().T)


def outcomes(rows, stored, v, gain=0.5):
    m = v.conj().T @ decoder(rows, gain)
    hits = np.diag(m @ stored @ m.conj().T).real
    return np.r_[hits, 1 - hits.sum()]


def minimum(rows):
    return np.linalg.eigvalsh(rows.conj().T @ rows)[0]


def pack(a):
    return np.rint(SCALE * np.asarray(a)).astype(np.int64).tolist()


def receipt():
    omega, v, _ = r.g.a.modes()
    weights = np.diag(v.conj().T @ Z @ v).real / 7
    price = ew.integrate(64) @ weights
    gibbs = np.exp(-omega)
    gibbs /= gibbs.sum()
    origin = (v * gibbs) @ v.conj().T
    pair = np.stack([origin - sign * Z / (7 * 32) for sign in [1, -1]])
    assert np.min(np.linalg.eigvalsh(pair)) > 0
    gram = {}
    for i, h in enumerate(r.g.ALL):
        u, _ = extract(i, 82)
        n = next(j for j in range(7, 83) if minimum(u[:j]) > 0.5)
        data = [outcomes(u, u @ rho @ u.conj().T, v) for rho in pair]
        np.testing.assert_allclose(
            data,
            np.c_[(gibbs + np.outer([-1, 1], weights) / 32) / 2, [0.5, 0.5]],
            atol=1e-13,
        )
        early = np.abs(u @ v[:, 0]) ** 2
        bad = outcomes(u, np.diag(early), v)
        gram[h] = dict(
            first_half=n,
            least_7_before_after=pack(
                [minimum(u[:7]), minimum(u[: n - 1]), minimum(u[:n])]
            ),
            reports_with_miss=pack(data),
            early_record_on_quiet=pack(bad),
            phase_i_slopes=pack([one_site(i, m, 1j) for m in range(3)]),
        )
    return dict(
        manifest_sha256=r.g.a.DATA["manifest_sha256"],
        letters=r.g.ALL,
        holders=[x["offset"] for x in r.g.a.DATA["records"]],
        layers=r.g.a.LAYERS,
        scale=SCALE,
        scale_applies_to="all readings, slopes and eigenvalues",
        witness=list(Z_COEFF),
        variation="Z/7",
        unit="relative radians per four local writes",
        omega=pack(omega),
        gibbs=pack(gibbs),
        mode_slopes=pack(weights),
        contacts=list(r.g.a.EDGES),
        work_slopes=pack(price),
        action_slope=pack(omega @ weights),
        entropy_slope=pack(omega @ weights / 2),
        stops=[5 + 4 * j for j in range(82)],
        trial_order=["minus 1/32", "plus 1/32"],
        short_order=["norm", "A", "B", "AB", "AF", "BF", "BC"],
        short_reports=pack(shots(pair).T),
        arms=gram,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
