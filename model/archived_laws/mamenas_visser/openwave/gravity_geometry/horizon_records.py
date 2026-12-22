"""Exact zero-error public alphabets and a census of archived intercell boundaries."""

import json
import math
import numpy as np
from mpmath import iv
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from common import HERE, USB, archive_json, digest, result
from interval_check import interval
from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reader import peer

EDGES = tuple(e for e in law.LABELLING if 0 in e)
WORDS = ((7, 0, 26, 12, 31, 19, 1, 30, 8), (2, 17, 11, 30, 20, 9, 29, 6, 0))
BASIS = np.eye(6)
TRIALS = 2**14


def certified_turn(q, phi):
    v = iv.matrix([0, 1, phi])
    u = {
        1: [1, phi, 0],
        5: [phi, 0, 1],
        7: [-1, phi, 0],
        10: [-phi, 0, 1],
        11: [0, -1, phi],
    }[q]
    u = iv.matrix(u)
    cross = iv.matrix(
        [
            v[1] * u[2] - v[2] * u[1],
            v[2] * u[0] - v[0] * u[2],
            v[0] * u[1] - v[1] * u[0],
        ]
    )
    w = -(iv.pi / 5) * (iv.sqrt(2) * (u + v) + cross) / 4
    n = iv.sqrt(sum(x * x for x in w))
    x, y, z = w
    h = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return iv.eye(3) + h * (iv.sin(n) / n) + (h * h) * ((1 - iv.cos(n)) / n**2)


def determinant(rows):
    a = [list(row) for row in rows]
    det = iv.mpf(1)
    for k in range(len(a)):
        row = max(range(k, len(a)), key=lambda i: abs(float(a[i][k].mid)))
        if row != k:
            a[k], a[row] = a[row], a[k]
            det = -det
        pivot = a[k][k]
        assert pivot.a > 0 or pivot.b < 0
        det *= pivot
        for i in range(k + 1, len(a)):
            ratio = a[i][k] / pivot
            for j in range(k + 1, len(a)):
                a[i][j] -= ratio * a[k][j]
    return interval(det)


def support_certificate():
    golden = (1 + iv.sqrt(5)) / 2
    cert, tables = [], []
    assert EDGES == ((0, 1), (0, 5), (0, 7), (0, 10), (0, 11))
    for sector, phi in enumerate((golden, 1 - golden)):
        words = [iv.eye(3)]
        numeric = [np.eye(3)]
        sub = slice(3 * sector, 3 * sector + 3)
        for e in EDGES:
            turn = certified_turn(e[1], phi)
            actual = law.seam_kraus(e, math.sqrt(2))[sector][sub, sub].real
            np.testing.assert_allclose(
                actual,
                np.array([[float(turn[i, j].mid) for j in range(3)] for i in range(3)]),
                rtol=0,
                atol=1e-14,
            )
            words += [turn @ w for w in words]
            numeric += [actual @ w for w in numeric]
        indices = WORDS[sector]
        bound = determinant([list(words[i]) for i in indices])
        assert bound[0] * bound[1] > 0
        cert.append(dict(sector=sector, word_masks=indices, outward_determinant=bound))
        tables.append(np.array(numeric))
    return cert, tables


def decode(tables, rng):
    rows = []
    for letter in range(6):
        sector, k = divmod(letter, 3)
        mats = tables[sector]
        masks = np.zeros(TRIALS, dtype=int)
        state = np.broadcast_to(np.eye(3)[k], (TRIALS, 3)).copy()
        for i, e in enumerate(EDGES):
            partners = rng.integers(0, 6, TRIALS)
            overlap = np.where(
                partners // 3 == sector,
                state[np.arange(TRIALS), partners % 3] ** 2,
                0.0,
            )
            active = rng.random(TRIALS) < (1 - overlap) / 2
            masks[active] |= 1 << i
            state[active] = state[active] @ mats[1 << i].T
        corrected = np.einsum("nij,ni->nj", mats[masks], state)
        np.testing.assert_allclose(
            corrected,
            np.broadcast_to(np.eye(3)[k], corrected.shape),
            rtol=0,
            atol=4e-15,
        )
        clicks = np.sum(
            rng.random((TRIALS, 1)) > np.cumsum(state * state, axis=1)[:, :2], axis=1
        )
        raw = np.bincount(clicks, minlength=3)
        # Separate basis-projective readout on a copy in the repaired frame.
        z = np.cumsum(corrected * corrected, axis=1)[:, :2]
        messages = np.bincount(np.sum(rng.random((TRIALS, 1)) > z, axis=1), minlength=3)
        assert messages[k] == TRIALS
        rows.append(
            dict(
                sector=sector,
                letter=k,
                bare_basis_counts=raw.tolist(),
                recorded_word_counts=np.bincount(masks, minlength=32).tolist(),
                decoded_basis_counts=messages.tolist(),
            )
        )
    return rows


def boundaries():
    cfg = archive_json("protocol.json")
    expected = json.loads((USB / "manifest.json").read_text())["files"]
    recipe = json.loads((HERE / "inputs.json").read_text())["archive_reader_sha256"]
    assert digest(USB / "reader.py") == recipe
    vectors = law.port_vectors()[0]
    rows = []
    for level in (0, 1, 2, 6):
        n = 20 * 4**level
        arrays = []
        for key in ("gates", "external"):
            path = USB / f"L{level}.{key}"
            assert digest(path) == expected[path.name]["sha256"]
            arrays.append(np.memmap(path, np.uint8, mode="r", shape=(n, 3)))
        gates, signs = arrays
        nodes, links = [], []
        ant = 0
        measured = [0, 0]
        silent = [0, 0]
        for cell in range(n):
            for slot in range(3):
                other, back = peer(cfg, level, cell, slot)
                if other <= cell:
                    continue
                nodes.append(cell)
                links.append(other)
                a = int(gates[cell, slot])
                p, q = a & 15, a >> 4
                assert int(gates[other, back]) == q + 16 * p
                marks = int(signs[cell, slot]) & 15
                assert marks == (int(signs[other, back]) & 15)
                measured[0] += marks.bit_count()
                measured[1] += 4
                if np.array_equal(vectors[p], -vectors[q]):
                    ant += 1
                    silent[0] += marks.bit_count()
                    silent[1] += 4
        graph = coo_matrix((np.ones(len(nodes), np.int8), (nodes, links)), shape=(n, n))
        components = connected_components(graph, directed=False, return_labels=False)
        assert components == 1 and 2 * len(nodes) == 3 * n
        rows.append(
            dict(
                level=level,
                cells=n,
                gateways=len(nodes),
                components=int(components),
                raw_AB_minus_and_reads=measured,
                antipodal_gateways=ant,
                antipodal_AB_minus_and_reads=silent,
            )
        )
    return rows


def run():
    cert, tables = support_certificate()
    rng = np.random.default_rng(280069)
    counts = decode(tables, rng)
    # For a live booking on an isolated gateway: input 0 aligned, input 1 orthogonal.
    # The common unitary preserves the Gram matrix, including on antipodal gateway labels.
    repeated = []
    for n in (1, 4, 12):
        miss = int(rng.binomial(2**17, 2.0**-n))
        repeated.append(
            dict(
                visits=n,
                enrolled_one_messages=2**17,
                missed_one=miss,
                exact_miss=2.0**-n,
                false_positive_probability=0,
            )
        )
    return dict(
        seed=280069,
        independent_copies_per_letter=TRIALS,
        supported_applied_probability=5 / 12,
        basis_certificate=cert,
        terminal_only_M0=2,
        shared_word_M0=6,
        N_out_nats=[math.log(2), math.log(6)],
        messages=counts,
        cut_census=boundaries(),
        gateway_repetition=repeated,
        isolated_one_use_shannon_capacity_bits=math.log2(5 / 4),
    )


if __name__ == "__main__":
    result("horizon-records", run())
