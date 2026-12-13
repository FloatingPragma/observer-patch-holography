"""No independent colour circulation in the compressed two-hop gauge trial."""

from collections import defaultdict

import numpy as np

from ..centre_gauge.study import (
    LABELS,
    RIM,
    Contact,
    Q,
    Y,
    residual,
    reference,
    masks,
    two_visits,
    validate_source,
)
from .minimal import centre, verify
from .flight import apparatus
from .rule import full


def test_reconstruction_and_blind_control():
    verify()
    _, _, _, _, fields, residues, _ = apparatus()
    assert all(centre(f, z % 2) == z for f, z in zip(fields, residues, strict=True))
    a = Contact(4, 0, 0, 9, 0, 0)
    b = Contact(4, 0, 0, 9, 3, 0)
    assert full(a) == a and full(b).right == 4


def test_one_bit_gauge():
    g = apparatus()[0]
    # Add a uniform, signed, closed electric circulation to the original setup.
    for z, f in ((1, -1), (5, 1)):
        assert centre(f, 1) == z
        assert RIM[0] == RIM[-1] and all(g.has_edge(i, j) for i, j in zip(RIM, RIM[1:]))
        groups = defaultdict(lambda: np.zeros((5, 5)))
        for i in LABELS:
            validate_source(g, i, z)
            assert all(centre(x, c % 2) == c for x, c in reference(i))
            first = two_visits(Contact(i, 0, 0, 9, 0, 1))
            second = two_visits(
                Contact(i, 0, f, 16 - f * f, centre(f, 1), first.credit)
            )
            assert first.right == second.right == i
            for c in (first, second):
                assert c.z == centre(c.f, c.z % 2)
            for k in LABELS:
                if Y[i] == Y[k]:
                    data = residual(i, k, [first, second])
                    links, b, drive = data
                    assert b == 1 and drive == Q[i] - Q[k]
                    assert all(centre(field, c % 2) == c for field, r, c in links)
                    groups[data][k - 1, i - 1] = 1
        # Equality of all three sector projectors preserves the complete
        # 904,320-probability table regardless of their external flux names.
        assert np.array_equal(list(groups.values()), masks(None))
