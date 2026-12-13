"""Four separate local settings reconstruct the colour range test from terminal reports."""

from itertools import product, combinations
import numpy as np

from ...dynamics import Sector
from ...source import check_chart
from ...research.registered_persistence.read import COUNTS
from ...research.free_records.box import cli

ORDER = (0, 16, 12)
SETTINGS = ("ZZZ", "XXX", "XYY", "XXY")
ANSWERS = np.array(list(product([1, -1], repeat=3)))
SITES = (4, 2, 1)
B = dict(
    Z=np.eye(2),
    X=np.array([[1, 1], [1, -1]]) / np.sqrt(2),
    Y=np.array([[1, -1j], [1, 1j]]) / np.sqrt(2),
)


def terminal(a):
    """Local Born distributions, in the order of the eight sign triples."""
    result = {}
    for setting in SETTINGS:
        u, v, w = (B[j] for j in setting)
        matrix = np.kron(np.kron(u, v), w)[:, SITES]
        result[setting] = (abs(matrix @ a) ** 2).sum(axis=1)
    return result


def compare(data):
    """Uses only the signs reported from independent preparations."""
    for p in data.values():
        np.testing.assert_allclose(sum(p), 1, atol=2e-11, rtol=0)
        assert min(p) >= 0
    diag = data["ZZZ"][list(SITES)]
    if not np.isclose(diag.sum(), 1, atol=2e-11, rtol=0):
        raise ValueError("missing or multiple reports")
    m = np.diag(diag).astype(complex)
    for i, j in combinations(range(3), 2):
        signs = ANSWERS[:, i] * ANSWERS[:, j]
        c = data["XXX"] @ signs
        d = data["XYY" if i == 0 else "XXY"] @ signs
        m[i, j] = (c - 1j * d) / 2
        m[j, i] = m[i, j].conjugate()
    return m


def score(left, right):
    return float((1 - np.trace(left @ right).real) / 2)


def odd(m):
    return [
        float((m[i, i] + m[j, j] - m[i, j] - m[j, i]).real / 2)
        for i, j in ((0, 1), (1, 2), (0, 2))
    ]


def launch(chart, tag=2, owner=0):
    contacts = tuple(tuple(x["edge"]) for x in chart["contacts"])
    return Sector(contacts, {i: tag if i == owner else 1 for i in ORDER}, (-1, -2))


def packet(s, n, marked=False):
    assert len(set(s.fluxes)) == 1
    k = [s.owners.index(i) for i in ORDER]
    indices = [next(j for j, w in enumerate(s.words) if w[t] != 1) for t in k]
    if not marked:
        return s.evolve(n)[indices, None]
    assert n >= 2
    return np.column_stack(
        [
            a * s.evolve(n - 2, v)[indices]
            for a, v in zip(s.evolve(2), np.eye(3), strict=True)
        ]
    )


def read(mounted=False):
    chart = check_chart(mounted)
    s = launch(chart)
    counts = sorted(set(COUNTS) | {n + 2 for n in COUNTS})
    full = {}
    rows = []
    for n in counts:
        data = terminal(packet(s, n))
        m = compare(data)
        full[n] = m
        row = dict(
            count=n, settings={k: p.tolist() for k, p in data.items()}, odd=odd(m)
        )
        if n >= 2:
            copied = compare(terminal(packet(s, n, True)))
            row["marked_equal"] = score(copied, copied)
        rows.append(row)
    checks = [
        dict(count=n, equal=score(full[n], full[n]), apart=score(full[n], full[n + 2]))
        for n in COUNTS
    ]
    uniform = compare(terminal(np.ones((3, 1)) / np.sqrt(3)))
    return dict(
        chart=chart,
        owners=list(ORDER),
        answers=ANSWERS.tolist(),
        tag=2,
        rows=rows,
        comparison=checks,
        uniform_odd=odd(uniform),
        frozen_apart=score(full[0], full[0]),
    )


if __name__ == "__main__":
    cli(read, __file__)
