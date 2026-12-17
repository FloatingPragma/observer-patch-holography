"""Finite release of a negative among neutral singles, with one vacant home."""

from dataclasses import dataclass
from itertools import pairwise
import json

import numpy as np
from scipy.sparse import csr_matrix, kron

from ...common.settled.velocity import velocity
from .. import charge, records, replay
from ..passage import route


@dataclass(frozen=True)
class Guide:
    level: int
    homes: tuple
    ranks: tuple

    @property
    def contacts(self):
        return sorted(range(len(self.ranks)), key=self.ranks.__getitem__)

    @property
    def groups(self):
        order = self.contacts
        sets = charge.release.layers([(i, i+1) for i in order])
        return tuple(tuple(sorted(order[k] for k in group)) for group in sets)


def guides():
    g, _ = route.enrolled(route.field_extra.registration())
    yield Guide(202, tuple(route.lens.BASE+i for i in route.PATH),
                tuple(g.edges[e]["rank"] for e in pairwise(route.PATH)))
    g, rank = velocity.sphere(4)
    path = tuple(velocity.longest_line(g))
    yield Guide(4, path, tuple(rank[frozenset(e)] for e in pairwise(path)))


def columns():
    data = json.loads((replay.HERE / "dimer/columns.json").read_bytes())
    assert data["commit"] == replay.VERSION and data["unit"] == replay.UNIT
    table = {}
    for f, a, b, u, v, x, y in data["table"]:
        table[f, a, b] = np.array([complex(u, v), complex(x, y)])/replay.UNIT
    assert len(table) == 19*16
    return table


def fields(n, contrast):
    """Integer fluxes with the negative at zero. Zero contrast switches the price off."""
    if contrast not in (-1, 0, 1, 3):
        raise ValueError("Unregistered electric preparation")
    return (-3+contrast*(-1)**np.arange(n-1))//2 if contrast else np.zeros(n-1, int)


def placements(n):
    return np.where(~np.eye(n, dtype=bool))


class Release:
    """One full layer from the Collider, including the prices on inactive links."""

    def __init__(self, n, contrast, *, parents=None, initial=None, priced=True, mark=5):
        self.n = n
        self.contrast = contrast
        if mark not in (1, 5):
            raise ValueError("Unregistered carrier")
        jump = -int(charge.release.CHARGE_THIRDS[mark])
        if parents is None:
            parents = tuple(range(n-1))
            initial = fields(n, contrast)
            priced = contrast != 0
        elif contrast is not None or len(parents) != n-1:
            raise ValueError("Supply the ordered parents and reference fields on the tree")
        self.parents = parents
        f = np.array(initial, int)
        assert f.shape == (n-1,) and (priced or not f.any())
        t = columns()
        # A step from a parent to a child changes only the joining link.
        self.flux = np.empty((n, n-1), int)
        self.flux[0] = f
        for j, i in enumerate(parents, 1):
            assert 0 <= i < j
            self.flux[j] = self.flux[i]
            if priced:
                self.flux[j, j-1] += jump
        self.base = np.exp(-1j*int(f @ f)/108)
        self.idle = np.prod([[t[e, 4, 4][0] for e in row] for row in self.flux], axis=1)
        self.vacancy = np.stack((t[0, 0, 4], t[0, 4, 0][::-1]), axis=1)
        self.single = []
        for i, left in enumerate(f):
            right = self.flux[i+1, i]
            if priced:
                # The charge has the same exchange with a vacancy as with a neutral.
                assert np.array_equal(t[left, mark, 0], t[left, mark, 4])
                assert np.array_equal(t[right, 0, mark], t[right, 4, mark])
                moving = np.stack((t[left, mark, 0], t[right, 0, mark][::-1]), axis=1)
                moving = moving / [t[left, 4, 4][0], t[right, 4, 4][0]]
            else:
                moving = self.vacancy
            self.single.append(moving)

    def layer(self, group, separate=False):
        """The independent reference also admits x=y. Physical columns omit it."""
        n = self.n
        a, b = np.eye(n, dtype=complex), np.eye(n, dtype=complex)
        partner = np.arange(n)
        for k in group:
            i, j = self.parents[k], k+1
            assert partner[i] == i and partner[j] == j
            partner[i], partner[j] = j, i
            block = np.ix_([i, j], [i, j])
            a[block] = self.single[k]
            b[block] = self.vacancy
        # The active link's price has already been divided out on the input side.
        a *= self.idle
        if separate:
            return kron(csr_matrix(a), csr_matrix(b), format="csr")
        x, y = placements(n)
        pos = x*n+y
        pairs = np.flatnonzero(partner[x] == y)
        # On the same bond swap both names at once, with one exchange.
        u = kron(csr_matrix(a), csr_matrix(b), format="csc")[pos, :][:, pos]
        u.data[np.repeat(partner[x] == y, np.diff(u.indptr))] = 0
        u.eliminate_zeros()
        i, j = x[pairs], y[pairs]
        swapped = np.searchsorted(pos, j*n+i)
        local = csr_matrix((np.r_[a[i, i], a[j, i]],
                            (np.r_[pairs, swapped], np.tile(pairs, 2))), shape=u.shape)
        return u.tocsr()+local

    def gates(self, guide, separate=False):
        assert self.n == len(guide.homes)
        return [self.layer(group, separate) for group in guide.groups]


if __name__ == "__main__":
    records.save("dimer/columns.json", replay.collider(vacancy=True))
