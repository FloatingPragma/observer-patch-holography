"""All single-ray reset and terminal match choices, averaged over the twelve rays."""

import numpy as np

from . import mechanical_wall as wall, one_visit


def launches():
    # Integer columns, incoherent across columns. Include two non-marker checks.
    v = np.eye(729)[:, 3 ** np.arange(5, -1, -1)]
    ring = v[:, [0, 1, 3, 5, 4, 2]]
    yield "dephased", v
    for k, name in enumerate(("outer", "middle", "inner"), 1):
        yield name, ring - np.roll(ring, k, axis=1)
    yield "even_inner", ring + np.roll(ring, 3, axis=1)
    three = one_visit.three()[:, None]
    yield "three", three
    uniform = np.zeros((729, 24))
    uniform[0] = 1
    yield "diluted_three", np.column_stack((three, uniform))


def matches(z):
    """Return 96 times each match by origin, count, sender and receiver."""
    # For reset-input colour a and terminal colour b write the rest as X_ba.
    # The ray second moment (I+swap)/12 gives
    # 12 p = 3 + ||sum_a X_aa||² / ||z||². The discarded colour is a column
    # label, so the sum over it is incoherent. Five turns and integer columns
    # keep the dyadic products and sums exact in binary64.
    sites = wall.s.ROWS
    norm = np.sum(z.real**2 + z.imag**2)
    hits = np.empty((2, 2, 6, 6), int)
    for sender, rows in enumerate(sites):
        old = z[rows].transpose(1, 0, 2).reshape(243, -1)
        start = np.zeros((729, 3, old.shape[1]), complex)
        for a in range(3):
            start[rows[a], a] = old
        for origin, layers in enumerate(((wall.A, wall.B), (wall.B, wall.A))):
            x = start
            for stop, layer in enumerate(layers):
                x = wall.turn(x, layer)
                for receiver, out in enumerate(sites):
                    k = sum(x[out[a], a] for a in range(3))
                    total = 8 * np.sum(k.real**2 + k.imag**2)
                    assert total % norm == 0
                    hits[origin, stop, sender, receiver] = 24 + total / norm
    return hits


def test_all_origins_and_rank():
    data = {}
    for name, z in launches():
        hits = matches(z)
        # One count sees the same partner average on every preparation.
        for h, layer in enumerate((wall.A, wall.B)):
            early = np.full((6, 6), 32)
            np.fill_diagonal(early, 96)
            for j in layer:
                early[j : j + 2, j : j + 2] = 64
            assert np.array_equal(hits[h, 0], early)

        ab, ba = data[name] = hits[:, 1]
        # In units of 1/96 a second touch gives 40+24q or 56−24q.
        o, m, i = [
            6 * np.sum(abs(z - z[wall.s.SWAP[j]]) ** 2) / np.sum(abs(z) ** 2)
            for j in range(3)
        ]
        for result, choices in [(ab, [o, (o + i) / 2]), (ba, [(o + m) / 2])]:
            allowed = [32, 64] + [v for q in choices for v in (40 + q, 56 - q)]
            assert np.isin(result, allowed).all()
        assert ab[2, 0] == 40 + o
        assert ab[2, 2] == 40 + (o + i) / 2
        assert ba[2, 2] == 40 + (o + m) / 2

    # Independent marker directions. Exact zero and equal columns give the
    # ceilings for any number of fresh copies at one origin. The displayed
    # triangular minor attains both ceilings and gives rank three together.
    ab, ba = np.stack(
        [data[key] - data["dephased"] for key in ("outer", "middle", "inner")],
        axis=-1,
    )
    assert not ab[:, :, 1].any()
    assert not ba[:, :, 2].any()
    assert np.array_equal(ba[:, :, 0], ba[:, :, 1])
    assert [ab[2, 0].tolist(), ba[2, 2].tolist(), ab[2, 2].tolist()] == [
        [2, 0, 0],
        [1, 1, 0],
        [1, 0, 2],
    ]
