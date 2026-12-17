"""Check the side rule by paths of shared signs and deliberately hidden bits."""

from math import gcd

import networkx as nx
import numpy as np

from . import side_signs as s
from .test_motion import saved


def graph(height, width, add=0):
    g = nx.Graph()
    for i, j in np.ndindex(height, width):
        if i in (0, height - 1) or j in (0, width - 1) or (i == 1 and j <= add):
            g.add_edge(("l", i - j), ("r", i + j), cell=(i, j))
    return g


def test_coprime_and_missing_modes():
    for h in range(2, 17):
        for w in range(2, 17):
            d = gcd(h - 1, w - 1)
            g = graph(h, w)
            assert len(g) == 2 * (h + w - 1)
            assert nx.number_connected_components(g) == 1 + d
            assert nx.number_connected_components(graph(h, w, d - 1)) == 2
            missing, _ = s.inverse(h, w)
            assert missing == d - 1
            assert s.inverse(h, w, d - 1)[0] == 0


def test_all_interior_products_by_path_cancellation():
    g = graph(8, 7)
    assert nx.is_forest(g) and len(g.edges) == 26 and len(g) == 28
    border = sorted(e["cell"] for _, _, e in g.edges(data=True))
    terms = []
    for i, j in np.ndindex(8, 7):
        path = nx.shortest_path(g, ("l", i - j), ("r", i + j))
        terms.append(
            sorted(border.index(g[a][b]["cell"]) for a, b in nx.utils.pairwise(path))
        )
    assert terms == s.inverse(8, 7)[1]
    for bank, record in enumerate(s.read()["banks"]):
        for (training, side, _, _), truth in zip(
            record["pilots_and_sides"], record["check_after_decoding"], strict=True
        ):
            words = s.unpack(side, 7)
            plane, i, j = np.unravel_index(truth[0], (7, 8, 7))
            recovered = np.bitwise_xor.reduce(words[plane, terms[i * 7 + j]])
            private_bit = truth[1]
            assert (int(recovered) ^ (s.ALL if bank else 0)) == training + (
                private_bit << 63
            )


def test_square_cannot_even_locate_one_hidden_sign():
    # Two equally likely sign lists in a shot. Flip every local
    # outcome in the component containing just the left endpoint.
    # This bijects the conditional samples with opposite private signs.
    g = graph(7, 7)
    for i in range(1, 6):
        for j in range(1, 6):
            part = nx.node_connected_component(g, ("l", i - j))
            assert ("r", i + j) not in part
            assert all((x in part) == (y in part) for x, y in g.edges)
            assert nx.has_path(graph(7, 7, 5), ("l", i - j), ("r", i + j))
    # Reducing to 4 edges of the section keeps every local name
    # but loses five independent comparisons.
    assert len(g.edges) - len(g) + nx.number_connected_components(g) == 5


def test_four_faces_without_other_input():
    report = s.run()
    assert report == saved("fringecheck")["sides"]
    for r in report["banks"]:
        assert r["off_sides"] == 210 and r["trials"] == 392
        assert r["full_signs_checked"] == 392**2 * 64
        assert r["failed_alignment_unresolved"] == 301
    # Moving the order on one side column changes the private answer
    # for exactly the products using it. This includes interior cells.
    _, terms = s.inverse(8, 7)
    base = np.zeros((1, 26), dtype="<u8")
    base[0, 1] = 1
    changes = s.solve(base, terms)[0].reshape(8, 7)
    assert changes[1:-1, 1:-1].any()
    assert changes[0, 1] == 1
