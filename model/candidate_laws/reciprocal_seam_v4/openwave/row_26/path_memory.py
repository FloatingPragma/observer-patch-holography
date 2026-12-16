"""The first measured position fixes the law of successive one-period returns."""

import json
from pathlib import Path

import numpy as np

from . import path_volume as pv

n = pv.n
OUT = Path(__file__).with_suffix(".json")

# Indices in lexicographic order of six-letter words with three uppers.
# Chosen by inspecting the response matrix. These are controls, not a fit
# of either the dynamics or a gravitational coefficient.
PAIRS = [(17, 2), (7, 6), (12, 7), (15, 11), (4, 3), (8, 2), (19, 0)]


def variations():
    terms = []
    for i, j in PAIRS:
        x = np.zeros_like(n.ID)
        x[i, j] = x[j, i] = 1
        assert not any(np.vdot(e, x) for e in n.basis([0, 1, 4, 5]))
        assert not any(np.any(y) for y in pv.lc.read(x, 0).values())
        terms.append(x)
    return np.stack(terms)


def responses(sheet):
    _, launch, loc, u, move = pv.schedule(sheet)
    a = (np.linalg.matrix_power(u, 19) @ launch)[loc]
    initial = a.conj().swapaxes(-2, -1) @ a
    blocks = u[loc[None, :, :, None], loc[:, None, None, :]]
    b = blocks.conj().swapaxes(-2, -1) @ blocks
    transition = b.trace(axis1=2, axis2=3).real / 20
    assert np.array_equal(transition > 0, move)
    np.testing.assert_allclose(
        b, transition[:, :, None, None] * n.ID, rtol=0, atol=2e-14
    )
    np.testing.assert_allclose(transition.sum(axis=1), np.ones(7), rtol=0, atol=2e-14)
    # Measure X at 57 and at 63, leaving the 60 appointment unmonitored.
    h = (u @ u)[np.ix_(loc[-1], loc[-1])] @ a[-1]
    return initial, transition, h.conj().T @ h


def matching(first, skip):
    """Cancel all six independent initial frequencies with six free controls."""
    terms = variations()
    m = np.einsum("kij,aji->ka", first, terms).real
    c = np.linalg.solve(m[:-1, :-1], m[:-1, -1])
    contrast = terms[-1] - np.einsum("a,aij->ij", c, terms[:-1])
    # Each row meets at most two pairs. A diagonal rephasing reverses them all.
    assert abs(c).sum() < 1.7 and abs(contrast).sum(axis=1).max() < 1.7
    signs = np.ones(20)
    signs[[2, 7, 15, 4, 19]] = -1
    assert np.array_equal(signs[:, None] * contrast * signs, -contrast)
    delta = float(np.vdot(contrast, skip).real)
    assert delta > 0.02084
    return contrast, c, delta


def report():
    sheet = pv.guide.registration()["1235"]
    first, t, skip = responses(sheet)
    variation, c, d = matching(first, skip)
    arms = [n.ID / 20 + sign * variation / 40 for sign in [1, -1]]
    frequencies = [np.einsum("kij,ji->k", first, r).real for r in arms]
    np.testing.assert_allclose(*frequencies, rtol=0, atol=1e-14)
    readings = []
    for r, f in zip(arms, frequencies, strict=True):
        joint = float(np.vdot(skip, r).real)
        readings.append(dict(first=f.tolist(), joint=joint, conditional=joint / f[-1]))
    return dict(
        manifest=json.loads(pv.guide.guide.OUT.read_text())["manifest"],
        start=pv.STOPS[0],
        position_names=[*sheet[0], sheet[1][3, 0][0]],
        transition=t.tolist(),
        pairs=PAIRS,
        cancellations=c.tolist(),
        remaining=d,
        monitored_return=float((t @ t)[-1, -1]),
        skip_plus=readings[0],
        skip_minus=readings[1],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
