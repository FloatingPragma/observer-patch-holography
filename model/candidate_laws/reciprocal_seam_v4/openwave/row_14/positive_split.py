"""Charged nine split into two independent alternating triples on the same guide."""

from itertools import permutations, product

import numpy as np
from scipy.linalg import expm, schur

from ..row_13.mobile_nine import m, s

UNIT = s.UNIT


def part(start, lower, upper, vacant):
    """Include outgoing cut exactly once, on the side just before it."""
    labels = (1, 1, 1) + (5,) * lower + (4,) * upper + (0,) * vacant
    words = sorted(set(permutations(labels)))
    sites = np.array(words)
    code = {row: i for i, row in enumerate(words)}
    incoming = -3 if start == 0 else -3 * (1 - lower)
    cuts = incoming + np.cumsum(np.asarray(m.Q)[sites], axis=1)
    assert np.all(cuts[:, -1] == (-3 * lower if start == 0 else 0))
    electric = (cuts**2).sum(axis=1) / 108
    eye = np.eye(len(sites))
    d = np.zeros_like(eye, dtype=complex)
    u = eye
    prefixes = []
    for links in s.LAYERS:
        h = np.diag(electric)
        for edge in links:
            j = edge - start
            if 0 <= j < len(labels) - 1:
                moved = sites.copy()
                moved[:, [j, j + 1]] = sites[:, [j + 1, j]]
                swap = eye[[code[tuple(row)] for row in moved]]
                swap[(sites[:, j] == 1) & (sites[:, j + 1] == 1)] *= -1
                h += s.G * (eye - swap)
        prefixes.append(d.copy())
        d += u.conj().T @ (h @ u)
        u = expm(-1j * h) @ u
    # The window at j begins after the prefix and adds the same prefix one
    # sweep later. Express all four operators at their common launch.
    window = np.stack([d - h + u.conj().T @ (h @ u) for h in prefixes])
    return sites, cuts, window, u


def measure(start, lower, upper, vacant):
    sites, cuts, window, u = part(start, lower, upper, vacant)
    d = window[0]
    t, v = schur(u, output="complex")
    z = t.diagonal()
    assert np.linalg.norm(u @ v - v * z) < 3e-12
    assert np.linalg.norm(v.conj().T @ v - np.eye(len(v))) < 3e-12
    assert np.linalg.norm(d - d.conj().T) < 1e-11
    cost = np.linalg.eigvalsh(window)
    assert cost.min() > 0 and cost.max() < 16
    chord = None
    if len(z) > 1:
        delta = abs(z[:, None] - z)
        gap = delta[np.triu_indices(len(z), 1)].min()
        assert gap > 0.000068
        chord = round(float(gap) * UNIT)
    stationary = np.einsum("ij,ij->j", v.conj(), d @ v).real
    return dict(
        size=len(sites),
        last=int(cuts[0, -1]),
        chord=chord,
        sweep=np.rint(cost[:, 0] * UNIT).astype(int).tolist(),
        stationary=round(float(stationary.min()) * UNIT),
    )


def read(mounted=False):
    rows = []
    for lower, upper, vacant in product(range(2), range(3), range(2)):
        cut = 3 + lower + upper + vacant
        rows.append(
            dict(
                cut=cut,
                left_LUV=[lower, upper, vacant],
                left=measure(0, lower, upper, vacant),
                right=measure(cut, 1 - lower, 2 - upper, 1 - vacant),
            )
        )
    route = m.route(11, mounted)
    chart = s.wiring(mounted)
    assert route["holders"][1:] == chart["holders"]
    assert route["holders"][0] == 1557806145
    return dict(
        **chart,
        held=route["holders"][0],
        incoming=-3,
        unit=UNIT,
        divisions=sorted(rows, key=lambda r: r["cut"]),
    )


verify = s.replay("divisions")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
