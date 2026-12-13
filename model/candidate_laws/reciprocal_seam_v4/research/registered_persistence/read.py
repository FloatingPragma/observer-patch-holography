"""Terminal receiver records on the registered Level 1 range control."""

from math import sqrt

import numpy as np

from ...dynamics import Sector
from ...source import check_chart
from ..free_records.box import cli

COUNTS = (0, 1, 2, 3, 4, 6, 16, 22, 37, 64, 1024)
BASES = {"Z": np.eye(2), "X": np.array([[1, 1], [1, -1]]) / sqrt(2)}


def bank(contacts, labels, links, source):
    """Fresh, independent evolutions of both sharp inputs in the original code."""
    if any(k in (2, 3) for k in labels.values()) or source in labels:
        raise ValueError("The receiver needs exactly one test colour")
    return tuple(
        Sector(contacts, {**labels, source: colour}, links) for colour in (2, 3)
    )


def reports(sectors, n):
    """Group by the reports the observers keep. Never align hidden column indices."""
    records = {}
    for j, s in enumerate(sectors):
        for w, f, a in zip(s.words, s.fluxes, s.evolve(n), strict=True):
            (i,) = (i for i, k in enumerate(w) if k in (2, 3))
            key = (s.owners[i], w[:i] + (None,) + w[i + 1 :], f)
            records.setdefault(key, np.zeros((2, 2), complex))[w[i] - 2, j] += a
    return records


def measure(records, unread_copy=False):
    """Each receiver returns a sign, or silence. Compare the matched basis last."""
    by_owner = {}
    for (owner, _, _), block in records.items():
        p = by_owner.setdefault(owner, np.zeros((2, 2, 2)))
        for i, b in enumerate(BASES.values()):
            if unread_copy:
                for proj in np.eye(2):
                    p[i] += abs(b @ np.diag(proj) @ block @ b.T) ** 2
            else:
                p[i] += abs(b @ block @ b.T) ** 2
    # Index order is receiver, basis, reported sign, prepared sign.
    total = sum(by_owner.values())
    np.testing.assert_allclose(total.sum(axis=1), 1, atol=2e-11, rtol=0)
    return by_owner


def spatial(s, n):
    """Minus sign on 0–16. A location copy suppresses just the cross terms."""
    k = s.edges.index((0, 16))
    a = s.evolve(n)
    minus = np.linalg.norm(a - a[s.swaps[k]]) ** 2 / 4
    distinguishable = s.swaps[k] != np.arange(len(a))
    mixture = (abs(a[distinguishable]) ** 2).sum() / 2
    return [float(minus), float(mixture)]


def read(mounted=False):
    chart = check_chart(mounted)
    contacts = tuple(tuple(x["edge"]) for x in chart["contacts"])
    other = {16: 1, 12: 1}
    links = (-1, -2)
    sectors = bank(contacts, other, links, 0)
    assert all(s.exterior == (3, 0, 0) for s in sectors)
    blank = Sector(contacts, {0: 1, **other}, links)
    rows = []
    for n in COUNTS:
        r = reports(sectors, n)
        live = measure(r)
        copied = measure(r, unread_copy=True)
        locations = []
        for h in sectors[0].owners:
            mass = live[h].sum(axis=1)
            p = float(mass[0, 0])
            np.testing.assert_allclose(mass, p, atol=2e-11, rtol=0)
            np.testing.assert_allclose(copied[h].sum(axis=1), mass, atol=2e-11, rtol=0)
            locations.append(p)
        assert all(not any(j in (2, 3) for j in word) for word in blank.distribution(n))

        def correct(t):
            return [float(np.trace(m) / 2) for m in sum(t.values())]

        rows.append(
            dict(
                count=n,
                position=locations,
                match_Z_X=correct(live),
                copy_Z_X=correct(copied),
                blank_click=0,
                odd_and_marked=spatial(sectors[0], n),
            )
        )
    return dict(
        source=chart,
        owners=list(sectors[0].owners),
        links=list(links),
        outward_exterior=list(sectors[0].exterior),
        comparisons=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
