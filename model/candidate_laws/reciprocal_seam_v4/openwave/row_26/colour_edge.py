"""Sector readout of the two charged preparations across a physical cut."""

import json
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import arb

from ..row_13 import free_pair_gap as guide
from ..row_13 import finite_threshold as f

OUT = Path(__file__).with_suffix(".json")
INPUTS = {"N": guide.N_PHASE, "P": guide.P_PHASE}


@lru_cache(maxsize=2)
def launch(side):
    old = json.loads(guide.OUT.read_bytes())["inputs"]
    file = INPUTS[side]
    assert sha256(file.read_bytes()).hexdigest() == old[file.name]
    chart = json.loads(file.read_bytes())
    data, x = guide.lines(side, chart)
    g, _ = f.panel(side)
    for a, b in zip(g.data, data, strict=True):
        np.testing.assert_array_equal(a, b)
    y = x.reshape(-1, 2)
    price = np.zeros((2, 2), complex)
    for row in f.LAYERS:
        price += y.conj().T @ (g.generator(row) @ y)
        y = g.layer(row) @ y
    z = x.reshape(-1, 2)
    np.testing.assert_allclose(z.conj().T @ z, np.eye(2), atol=1e-10)
    phases = np.array(chart["angles" if side == "P" else "phases"][:2]) / chart["unit"]
    assert np.linalg.norm(y - z * np.diag(z.conj().T @ y)) < 2e-11
    assert np.max(abs(np.diag(z.conj().T @ y) - np.exp(-1j * phases))) < 1e-9
    return g, x, price


def frames(g):
    """Column bases on the five singlets, ordered by left and right multiplicities."""
    a, b, _, d, e = g.signs
    eye = np.eye(5)
    blocks = {
        0: [(1, eye[:, None, :])],
        1: [(3, eye[:, None, :])],
        5: [(3, eye[:, :, None])],
        6: [(1, eye[:, :, None])],
    }
    for k, swap in ((2, a), (4, g.signs[-1])):
        eig, v = np.linalg.eigh(swap)
        assert (eig > 0).sum() == 2
        blocks[k] = [
            (dim, v[:, select].reshape(5, 1, -1) if k == 2 else v[:, select, None])
            for dim, select in ((6, eig > 0), (3, eig < 0))
        ]
    both = (eye + a) @ (eye + d) / 4
    pp = np.linalg.eigh(both)[1][:, -1]
    left = (eye - a) @ b / np.sqrt(3)
    right = (eye - d) @ e / np.sqrt(3)
    octets = np.stack((pp, right @ pp, left @ pp, left @ right @ pp), axis=1).reshape(
        5, 2, 2
    )
    blocks[3] = [(1, g.det[:, None, None]), (8, octets)]
    for pairs in blocks.values():
        v = np.column_stack([m.reshape(5, -1) for _, m in pairs])
        np.testing.assert_allclose(v.T @ v, eye, atol=1e-12)
    return blocks


def slices(w, x, h, frame):
    labels = np.array([(w[:, :h] == i).sum(1) for i in [1, 4, 5, 0]]).T
    types, index = np.unique(labels, axis=0, return_inverse=True)
    for i, (k, *_) in enumerate(types):
        ix = np.flatnonzero(index == i)
        bl = w[ix]
        left = np.unique(bl[:, :h], axis=0)
        right = np.unique(bl[:, h:], axis=0)
        nl, nr = len(left), len(right)
        np.testing.assert_array_equal(bl[:, :h], np.repeat(left, nr, axis=0))
        np.testing.assert_array_equal(bl[:, h:], np.tile(right, (nl, 1)))
        for dim, v in frame[k]:
            _, lhs, r = v.shape
            a = np.einsum("ijt,jab->tiab", x[ix], v)
            yield (
                k,
                dim,
                a.reshape(2, nl, nr, lhs, r)
                .transpose(0, 1, 3, 2, 4)
                .reshape(2, nl * lhs, nr * r),
            )


def weights(g, x, h):
    z = np.zeros((2, 2), complex)
    left = np.zeros((2, 2), complex)
    right = np.zeros((2, 2), complex)
    for k, d, a in slices(g.data[0], x, h, frames(g)):
        z += np.log(d) * np.einsum("iab,jab->ij", a.conj(), a)
        for side, t in ((left, a), (right, a.transpose(0, 2, 1))):
            # Factor the two-line marginal without a dense matrix on a long exterior.
            u, b, _ = np.linalg.svd(np.hstack(t), full_matrices=False)
            good = b > 1e-13
            y = u[:, good].conj().T @ t
            side += np.einsum("iab,jab,a->ij", y.conj(), y, -np.log(b[good] ** 2 / 2))
    return z, left, right


UNIT = 10**9
TOL = 50000


def ends(g, x, i):
    return np.array(
        [
            (abs(x[g.data[0][:, i] == label]) ** 2).sum(axis=(0, 1))
            for label in (0, 4, 5, 1)
        ]
    )


def enclosure(pair, rad=TOL):
    """Given endpoint frequency boxes, enclose every required multiplier."""
    rates = [[arb(int(z), rad) / UNIT for z in row] for row in pair]
    assert all(a > 0 and b > 0 for a, b in rates)
    d = [b - a for a, b in rates]
    edge = d[-1] * arb(3).log()
    return [
        sum(u * ab[j].log() for u, ab in zip(d, rates, strict=True)) / edge
        for j in (0, 1)
    ]


def pack(a):
    return np.rint(np.asarray(a) * UNIT).astype(int).tolist()


def slope(k):
    return (k[1, 1] - k[0, 0]).real


def receipt():
    route = guide.s.wiring()
    assert (
        route["manifest"]
        == "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    out = dict(
        route=route,
        unit=UNIT,
        frequency_radius=TOL,
        labels=["vacancy", "upper", "lower", "colour"],
        slopes=["edge", "left algebra", "right algebra"],
    )
    for side in ("N", "P"):
        g, x, cost = launch(side)
        cuts = []
        for h in range(1, 10):
            z, lhs, r = weights(g, x, h)
            cuts.append(
                dict(
                    prefix=h,
                    reference_edge=pack(np.trace(z).real / 2),
                    derivatives=pack([slope(k) for k in (z, lhs, r)]),
                )
            )
        out[side] = dict(
            input_sha256=sha256(INPUTS[side].read_bytes()).hexdigest(),
            exposure_change=pack(slope(cost)),
            cuts=cuts,
            ends=[pack(ends(g, x, i)) for i in [0, 9]],
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
