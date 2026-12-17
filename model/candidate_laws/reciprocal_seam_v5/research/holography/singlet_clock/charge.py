"""Nine occupied homes, three lowers and six positives with total charge -3 in thirds."""

from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ....base import calendar, release
from ....openwave.baryons import guide
from ....openwave.row_13 import embedding

LAYOUTS = tuple(combinations(range(9), 3))
LOWER = np.array([[j in a for j in range(9)] for a in LAYOUTS])
LAUNCH = ((3, 6, 8), (0, 5, 6), (2, 3, 6), (0, 2, 7))
LIST = ((6, 2), (7, 1, 5), (4, 0), (3,))
DIM = len(LAYOUTS) * 5


def registration():
    # Confirm the complete guide before removing the last contact.
    links, _, _ = guide.registration()
    source = embedding.chart()
    homes = source["holders"][:9]
    assert tuple(homes) == guide.PATH[:9]
    priority = source["priorities"][:8]
    assert priority == [links[i, i+1] for i in range(8)]
    order = np.argsort(priority).tolist()
    groups = release.layers([(homes[i], homes[i+1]) for i in order])
    assert tuple(tuple(order[j] for j in g) for g in groups) == LIST
    return dict(manifest=source["manifest"], homes=homes, priority=priority)


def fields(offset):
    cuts = np.cumsum(np.where(LOWER, -3, 1), axis=1)
    assert np.all(cuts[:, -1] == -3)
    return cuts[:, :-1] + offset


@lru_cache(maxsize=1)
def exchanges():
    signs = calendar.colour()
    swaps = []
    for edge in range(8):
        s = np.zeros((DIM, DIM))
        for i, mask in enumerate(LOWER):
            changed = mask.copy()
            changed[edge:edge+2] = mask[edge:edge+2][::-1]
            j = LAYOUTS.index(tuple(np.flatnonzero(changed)))
            # The order of positive ranks changes only at a positive pair.
            both = not mask[edge:edge+2].any()
            rank = np.count_nonzero(~mask[:edge])
            block = signs[rank] if both else np.eye(5)
            s[5*j:5*j+5, 5*i:5*i+5] = block
        np.testing.assert_allclose(s @ s, np.eye(DIM), rtol=0, atol=1e-13)
        swaps.append(s)
    return swaps


def layers(offset, cut=None, groups=LIST):
    """Exponentiate the whole matching, including any parked link price."""
    cost = np.sum(fields(offset)**2, axis=1) / release.PHASE_DENOMINATOR
    for group in groups:
        h = np.diag(np.repeat(cost, 5))
        for edge in group:
            if edge != cut:
                h += release.RATE * (np.eye(DIM) - exchanges()[edge])
        yield csr_matrix(h), csr_matrix(expm(-1j*h))


def sweep(offset, cut=None, groups=LIST):
    """Prefixes, full turn and the sum of the four pulled-back price readings."""
    u = np.eye(DIM, dtype=complex)
    d = np.zeros_like(u)
    prefixes = []
    for h, gate in layers(offset, cut, groups):
        prefixes.append(u)
        d += u.conj().T @ (h @ u)
        u = gate @ u
    return prefixes, u, d
