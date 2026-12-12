"""Independent source, full two-tip action and integer Gram test. No detector code imported."""

import json
from argparse import ArgumentParser
from itertools import pairwise, permutations, product
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ....openwave.row_13.released_field.complete_sphere import (
    MANIFESTS,
    enrollment,
    require,
)

HERE = Path(__file__).resolve().parent


def positive(panel):
    """Realify the reported 36-square complex matrix. Bound all roots above 0.046."""
    z = np.array(panel)
    require(z.shape == (36, 36, 2), "Gram shape")
    g = z[:, :, 0] + 1j * z[:, :, 1]
    h = np.block([[g.real, -g.imag], [g.imag, g.real]])
    require(np.array_equal(h, h.T), "Hermitian panel")
    a = np.rint(h * 10**9).astype(np.int64)
    require(np.allclose(a / 10**9, h, rtol=0, atol=1e-15), "Nine-place decimals")
    a = (a - 46000000 * np.eye(72, dtype=np.int64)).tolist()
    last = 1
    for j in range(72):
        pivot = a[j][j]
        require(pivot > 0, "Failed exact positive pivot")
        for u in range(j + 1, 72):
            for v in range(j + 1, 72):
                n, rem = divmod(a[u][v] * pivot - a[u][j] * a[j][v], last)
                require(rem == 0, "Inexact Bareiss")
                a[u][v] = n
        last = pivot
    return g


def source(graph, host, core):
    """Combine both weak writes and follow their actual material route before taking the local marginal."""
    centres = host["centres"]
    c, r = host["twin_birth"]["other_strict_seam"]
    a, b = host["strict_seam"]
    tip_route = host["twin_birth"]["first_tip_to_second"]
    require(
        c == core["centre"] and r == core["probe"] and len({a, b, c, r}) == 4,
        "Two strict births",
    )
    require(
        graph.has_edge(a, b) and graph.has_edge(c, r) and tip_route[0] == b,
        "Birth seams",
    )
    require(
        set(centres) == {a, c, tip_route[-1]} and set(graph[c]) == {*core["pair"], r},
        "Third holder",
    )
    support = nx.Graph([(a, b), (c, r)])
    routes = host["twin_birth"]["probe_routes"]
    for path in [tip_route, *routes]:
        require(nx.is_simple_path(graph, path), "Permitted path")
        support.add_edges_from(pairwise(path))
    require(nx.is_tree(support), "No hidden route circulation")
    # Entries of the weak amplitude matrix are in units of 1/4. Group
    # by exterior records to trace receivers without effecting a selection.
    columns = {}
    for first, second in product(repair_terms(0, 6), repeat=2):
        stocks = [0] * len(graph)
        stocks[a], stocks[b] = first.left, first.right
        stocks[c], stocks[r] = second.left, second.right
        before = stocks.copy()
        forward = list(pairwise(tip_route))
        for i, j in forward + forward[:-1][::-1]:
            t = swap_term(stocks[i], stocks[j])
            stocks[i], stocks[j] = t.left, t.right
        before[b], before[tip_route[-1]] = before[tip_route[-1]], before[b]
        require(before == stocks, "First weak partner routing")
        require(
            sum(2 + CHARGE_THIRDS[stocks[i]] for i in centres)
            + CHARGE_THIRDS[stocks[r]]
            == 0,
            "Balance",
        )
        key = (stocks[r], stocks[a], stocks[tip_route[-1]], first.collar, second.collar)
        col = columns.setdefault(key, [0, 0])
        col[stocks[c] - 4] += int(4 * first.amplitude * second.amplitude)
    weak = np.array(list(columns.values()), dtype=int)
    require(np.array_equal(weak.T @ weak, 8 * np.eye(2, dtype=int)), "Weak marginal")
    # Build the six tips by multiplying alternating signs, not by a wedge gate.
    eps = np.zeros((3, 3, 3), int)
    for i, j, k in permutations(range(3)):
        eps[i, j, k] = 1 if j == (i + 1) % 3 else -1
    raw = np.zeros((9, 81), int)
    at = centres.index(c)
    for word in product(range(3), repeat=6):
        value = sum(
            eps[i, j, k]
            * eps[i, word[0], word[1]]
            * eps[j, word[2], word[3]]
            * eps[k, word[4], word[5]]
            for i, j, k in permutations(range(3))
        )
        x, y = word[2 * at : 2 * at + 2]
        env = word[: 2 * at] + word[2 * at + 2 :]
        raw[3 * x + y, np.ravel_multi_index(env, (3,) * 4)] = value
    density = np.kron(raw @ raw.T, weak.T @ weak)
    require(
        int(np.trace(density)) == 48 * 16
        and np.array_equal(density @ density, 128 * density),
        "Rank-six source",
    )
    return density / 768


def turns(n):
    frames = [np.array(m.evalf(), float).T for m in oriented_cell_frames()]
    gates = []
    for v, u in zip(*frames, strict=True):
        # -i v× is Hermitian with eigenvalues {-1,0,1}. Pick its positive line.
        v = v / np.linalg.norm(v)
        cross = -1j * np.cross(np.eye(3), v)
        values, vectors = np.linalg.eigh(cross)
        require(abs(values[-1] - 1) < 1e-13, "Positive circular polarization")
        line = vectors[:, -1:]
        colour = expm((1j * n * np.pi / 6) * line @ line.conj().T)
        x, y, z = u / np.linalg.norm(u)
        weak = expm(
            (-1j * n * np.pi / 12)
            * np.array([[1 + z, x - 1j * y], [x + 1j * y, 1 - z]])
        )
        gates.append(np.kron(np.kron(colour, colour), weak))
    return gates


def run(archive):
    g = enrollment(archive)
    data = json.loads((HERE / "algebra.json").read_bytes())
    twin = json.loads((HERE.parent / "quark_flavour/readings.json").read_bytes())
    require(
        twin["level1_manifest_sha256"]
        == data["preparation"]["level1_manifest_sha256"]
        == MANIFESTS["level1"],
        "Manifest",
    )
    densities = [
        source(g, twin["preparations"][k], v)
        for k, v in data["preparation"]["hosts"].items()
    ]
    require(
        len(densities) == 4 and all(np.array_equal(densities[0], x) for x in densities),
        "Common reduction",
    )
    rho = densities[0]
    record = data["repeated"]
    measured = positive(record["calibration_gram_re_im"])
    for k in (1, 4):
        gates = turns(k)

        def word(seq, gates=gates):
            t = np.eye(18, dtype=complex)
            for i in seq:
                t = gates[i] @ t
            return t

        bank = np.stack(
            [
                word(seq)
                for seq in [()]
                + [(i,) for i in range(12)]
                + list(product(range(12), repeat=2))
            ]
        )
        require(
            np.linalg.matrix_rank((bank @ rho).reshape(157, -1), tol=1e-10) == 36,
            "Uncompressed rank",
        )
        if k == 1:
            continue
        panel = np.stack([word(seq) for seq in record["independent_words"]])
        gram = np.einsum("aij,bji->ab", panel.conj(), (panel @ rho).transpose(0, 2, 1))
        require(np.max(np.abs(gram - measured)) < 8e-10, "Rounded panel")
        for seq, re, im in record["held_word_and_two_plus_probabilities"]:
            ret = np.trace(word(seq) @ rho)
            require(abs(ret - (2 * re - 1 + 1j * (2 * im - 1))) < 1.5e-10, "Held trace")
    return "4 preparations, ranks 36 and 36, 72 positive exact pivots at 0.046, 12 held complex returns"


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    print(run(parser.parse_args().archive))
