"""Independent rank ceilings, native releases, and a spectral cross-check."""

from hashlib import sha256
from itertools import permutations, combinations
import json
import numpy as np
from scipy.linalg import schur
from . import junction as j


def test_reading_digests_by_integer_turns():
    """Keep the numerators of (I+i Swap) and round exact ties to even."""
    mat, size, _, _ = j.basis(6, j.EDGES)
    ties = 0
    for key, row in json.loads(j.OUT.read_bytes())["samples"].items():
        word = tuple(map(int, key))
        words = np.array(sorted(set(permutations(word))))
        ids = j.table(words, mat[size <= 5])
        flips = []
        for a, b in j.EDGES:
            p = np.arange(6)
            p[a], p[b] = b, a
            flips.append(j.table(words, [p])[0])
        x = (words == word).all(axis=1).astype(np.int64)
        y = np.zeros_like(x)
        readings = []
        for t in range(7):
            denominator = 1 << (5 * t)
            assert x @ x + y @ y == denominator
            real = x[ids] @ x + y[ids] @ y
            imag = y[ids] @ x - x[ids] @ y
            # Each numerator is at most 2**30, even before scaling by 10**9.
            q, r = np.divmod(np.stack([real, imag]) * 10**9, denominator)
            halfway = 2 * r == denominator
            ties += np.count_nonzero(halfway)
            readings.append(q + ((2 * r > denominator) | (halfway & (q % 2 == 1))))
            for f in flips:
                x, y = x - y[f], y + x[f]
        packed = np.stack(readings, axis=1).astype("<i8")
        assert sha256(packed.tobytes()).hexdigest() == row["reading_sha256"]
    assert ties == 425


def test_record_and_dimensions():
    got = json.loads(j.OUT.read_bytes())
    assert got == j.predict()
    assert got["exact"]["history_lower"] == 511
    assert [r["remaining_upper"] for r in got["exact"]["local"]] == [
        [21, 6, 1],
        [70, 19, 7, 1],
        [246, 119, 34, 8, 2],
    ]

    # Any decreasing four-tuple reduces to earlier permutations by antisymmetry.
    def avoid(n):
        return sum(
            all(
                not (p[a] > p[b] > p[c] > p[d])
                for a, b, c, d in combinations(range(n), 4)
            )
            for p in permutations(range(n))
        )

    assert [avoid(n) for n in (3, 4, 5, 6)] == [6, 23, 103, 513]
    for n in (3, 4, 5):
        _, _, gram, _ = j.basis(n, [(i, i + 1) for i in range(n - 1)])
        assert len(j.reduce_mod(gram, 101)[1]) == avoid(n)
    # Three possible omitted leaves. Pair spaces intersect on four holders.
    assert 3 * avoid(5) - 3 * avoid(4) + avoid(3) == 246
    # Four independent antisymmetries on distinct connected four-sets.
    graph = j.nx.Graph(j.EDGES)
    assert (
        sum(j.nx.is_connected(graph.subgraph(q)) for q in combinations(range(6), 4))
        == 4
    )
    # Independent functionals killing every proper-subset history.
    rows = []
    for z in (np.array([1, -1, 0]), np.array([1, 1, -2])):
        assert sum(z) == 0
        rows.append([sum(z**2) ** 3, sum(z**3) ** 2])
    assert rows == [[8, 0], [216, 36]]


def test_cost_on_all_words():
    mat, size, gram, actions = j.basis(6, j.EDGES)
    assert np.all(gram.diagonal() == 729)
    data = json.loads(j.CAL.read_bytes())
    x = np.array(data["weights"]) / data["scale"]
    coeff = x[0] + 1j * x[1]
    # Exhaust all multisets of six colours up to simultaneous relabelling.
    for text in ["111111", "111112", "111122", "111123", "111222", "111223", "112233"]:
        sector, words = j.sector_data(tuple(map(int, text)))
        u, contact = j.operator(words)
        ident = np.eye(len(words))
        phase = np.exp(-3j * sum(k * k for k in sector.fluxes[0]) / 108)
        native = np.stack([sector.evolve(3, v) for v in ident.astype(complex)]).T
        assert np.linalg.norm(native - phase * u) < 1e-11
        # Independent dephasing in the native order.
        t, v = schur(native, output="complex")
        z = t.diagonal()
        assert np.linalg.norm(t - np.diag(z)) < 1e-11
        target = (
            v
            @ ((v.conj().T @ sum(contact) @ v) * (abs(z[:, None] - z) < 1e-7))
            @ v.conj().T
        )
        actual = np.zeros_like(target)
        bank = ident[j.table(words, mat[size <= 5])].reshape(len(coeff[0]), -1)
        for row in coeff[::-1]:
            actual = (row @ bank).reshape(target.shape) + u.conj().T @ actual @ u
        assert np.linalg.norm(actual - target) < 1e-8
        # Cross-check action sign and the trace-coordinate pullback on one subset.
        if text == "111112":
            for i in [0, 3, 12, 15, 123, 293]:
                sample = np.eye(len(words))[j.table(words, mat)[i]]
                op = np.eye(len(words))[j.table(words, mat)]
                trace = np.einsum("iab,ab->i", op, sample)
                next_trace = np.einsum("iab,ab->i", op, u.conj().T @ sample @ u)
                assert np.array_equal(
                    j.pullback(trace[None], actions, 1j)[0], 32 * next_trace
                )


def test_contrast_and_closed_arm_control():
    rows = json.loads(j.OUT.read_bytes())["samples"]
    for a, b in [("211323", "312312"), ("111222", "221211")]:
        assert sorted(a) == sorted(b)
        assert rows[a]["first_sweep"] == rows[b]["first_sweep"]
        assert min(rows[b]["estimates"]) - max(rows[a]["estimates"]) > 0.54
    # Changing only the activation of the last contact keeps every charge fixed.
    _, words = j.sector_data(tuple(map(int, "211323")))
    u, _ = j.operator(words)
    ident = np.eye(len(u))
    p = []
    for i, k in j.EDGES:
        perm = np.arange(6)
        perm[i], perm[k] = perm[k], perm[i]
        p.append((ident - ident[j.table(words, [perm])[0]]) / 2)
    g = [ident - (1 + 1j) * a for a in p]
    closed = g[3] @ g[2] @ g[1] @ g[0]
    assert np.array_equal(g[4] @ closed, u)
    q = 2 * (p[1] + p[2]).astype(complex)
    for a, b in ((1, 3), (0, 3), (0, 2)):
        q += p[a] + 2 * g[a].conj().T @ p[b] @ g[a]
    assert np.array_equal(closed @ q, q @ closed)
    assert np.linalg.norm(u @ q - q @ u) > 1
