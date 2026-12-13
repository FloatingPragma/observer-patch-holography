"""Does one conserved port comparison exclude even coherent neutral divisions?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh

from . import filtered_split as f
from . import protected_split as p
from .joint_rates import replay

ANGLE = 1.82


def divisions(w):
    # Both fragments must contain a lower and three positive ranks.
    return ((np.cumsum(w == 1, axis=1) == 3) & (np.cumsum(w == 5, axis=1) == 1))[:, 3:8]


def columns(data, mask):
    """Embed the normalized product of the two alternating colour triples."""
    w = data[0]
    d = p.e.projection()[1]
    return kron(eye(len(w), format="csr")[:, mask], d[:, None], format="csr")


def travel(data, mask, origin=0, reverse=False):
    """Propagate the split columns, with optional transpose of the sweep."""
    w, _, _, cuts = data
    rank = np.cumsum(w == 1, axis=1)
    swaps, _ = p.e.projection()
    start = columns(data, mask)
    x = start
    phase = diags(np.repeat(np.exp(-1j * (cuts**2).sum(1) / 108), 5))
    rows = np.arange(len(w))
    layers = p.LAYERS[origin:] + p.LAYERS[:origin]
    for layer in reversed(layers) if reverse else layers:
        x = phase @ x
        for k in layer:
            a, b, ix = p.e.m.release.block(k, p.G, *data)
            mat = coo_matrix((b[:, 0], (ix, rows)), shape=(len(w), len(w))) + diags(
                a[:, 0]
            )
            gate = kron(mat, eye(5), format="csr")
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            for j, s in enumerate(swaps, 1):
                cc = both & (rank[:, k] == j)
                if np.any(cc):
                    gate += kron(diags(b[:, 0] * cc), s - np.eye(5), format="csr")
            x = gate @ x
    x.eliminate_zeros()
    return x


def score(data, mask, origin=0):
    """Compress only at the ends of the comparison."""
    return np.exp(1j * ANGLE) * (columns(data, mask).T @ travel(data, mask, origin))


def residual(x):
    return float(np.max(np.sum(abs(x), axis=1)))


def factor(h):
    # Negative controls with a larger score must not pass this test.
    lower = cholesky(h, lower=True)
    assert residual(h - lower @ lower.conj().T) < 1e-8
    return lower


def certificate(h, groups, masks, bound):
    """Check positivity on the five fixed cuts and on their linear span."""
    for good in masks.T:
        factor(0.915 * np.eye(good.sum()) - h[good, :][:, good].toarray())
    middle = groups == 0
    sides = [groups < 0, groups > 0]
    assert [int(np.sum(k)) for k in [*sides, middle]] == [2160, 2160, 3600]
    assert h[sides[0], :][:, sides[1]].count_nonzero() == 0
    a = bound * eye(len(groups)) - h
    centre = a[middle, :][:, middle].toarray()
    for side in sides:
        lower = factor(a[side, :][:, side].toarray())
        link = a[side, :][:, middle].toarray()
        x = solve_triangular(lower, link, lower=True)
        diff = lower @ x - link
        assert residual(diff) < 1e-8 and residual(diff.T) < 1e-8
        centre -= x.conj().T @ x
    factor(centre)


def compare(data, frame):
    out = frame.copy()
    step = p.advance(data)
    for n in range(4):
        step(out, n)
    z = np.exp(1j * ANGLE) * (frame.conj().T @ out)
    effects = (2 * np.eye(6) + z + z.conj().T) / 4
    return np.rint(p.UNIT * p.measure(effects[None])[0]).astype(int).tolist()


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert all(ref[k] == v for k, v in chart.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ANGLE == f.ANGLE and f.PASSES == 3
    data, launch = p.layout()
    frame = p.prepare(data, launch)[0]
    filtered = f.filter_frame(data, frame)
    w = data[0]
    cuts = divisions(w)
    mask = cuts.any(axis=1)
    s = score(data, mask)
    h = (s + s.conj().T) / 2
    groups = np.sum(w[mask, :6] != 0, axis=1) - 4
    certificate(h, groups, cuts[mask], 0.959)
    # Existence of a near-extremal control is checked by a single Rayleigh
    # quotient. Convergence to the largest eigenvalue is unnecessary.
    _, x = eigsh(h, k=1, which="LA", tol=1e-7, v0=np.ones(h.shape[0]))
    coherent = float(np.vdot(x, h @ x).real / np.vdot(x, x).real)
    assert coherent > 0.958
    del h, s
    z = score(data, mask, origin=1)
    # The shifted origin needs a separate calibration. Reversal and
    # reflection map the two measured origins onto the two remaining ones.
    certificate((z + z.conj().T) / 2, groups, cuts[mask, :0], 0.9607)
    fourth = f.fourth_frame(data, filtered)
    return dict(
        **chart,
        manifest=ref["manifest"],
        source_sha256=sha256(raw).hexdigest(),
        unit=p.UNIT,
        phase=ANGLE,
        fixed_sizes=cuts.sum(0).tolist(),
        union_size=int(mask.sum()),
        fixed_ceiling=0.9151,
        union_ceiling=0.9591,
        coherent_control=round(coherent, 7),
        unfiltered=compare(data, frame),
        filtered=compare(data, filtered),
        fourth=compare(data, fourth),
        shifted_ceiling=0.9608,
    )


verify = replay("unfiltered", "filtered", "fourth")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
