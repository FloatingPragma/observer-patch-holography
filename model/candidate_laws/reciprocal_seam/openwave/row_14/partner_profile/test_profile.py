"""Independent small checks of the detectors, the aperture and the sign bound."""

import json
from fractions import Fraction as F
from itertools import combinations, product

import networkx as nx
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_14.partner_profile import (
    measure as m,
)
from model.candidate_laws.reciprocal_seam.openwave.row_14.partner_profile.resolution import (
    classify,
    replay,
)


def test_wrong_peer_and_sign_threshold():
    with pytest.raises(ValueError, match="Facing signs"):
        m.compare({(0, 4): 1, (4, 0): 1})
    # In 12 equal-weight pairs let k pairs have both exterior terminals upper.
    for k in range(13):
        v = F(2 * (12 - k) + 6 * k, 8 * 12)
        q = F((12 - k) - 2 * k, 36)
        assert m.inner_bound(v) == q
        assert (q > 0) == (v < F(5, 12))


def test_numerical_anchors_and_no_exterior_shortcut():
    r = json.loads((m.HERE / "readings.json").read_text())
    h = nx.Graph(r["surveys"]["level202"])
    exits = {u for u, n in r["surveys"]["exits202"] if n}
    d = dict(nx.all_pairs_shortest_path_length(h))
    to_edge = {u: min(d[u][x] for x in exits) for u in h}
    margins = []
    for a, b, c, p in m.connected(h, m.AB):
        core = ({c} | set(h[a]) | set(h[b]) | set(h[c])) - {p}
        margins.append(
            min(to_edge[u] + 2 + to_edge[v] - d[u][v] for u, v in combinations(core, 2))
        )
    assert len(margins) == 14 and min(margins) == 1
    for level in ("level1", "level202"):
        item = r[level]["first"]
        for name, expected in [("direct", F(1, 3)), ("changed", F(-1, 6))]:
            rows = item[name]["outcomes"]
            assert (
                sum(
                    row["cut_AB_in_thirds"]
                    for row in rows
                    if row["weak_labels_ABCP"][-1] == 4
                )
                == 6 * expected
            )
        gap = r[level]["first_cycle"]["neutral_minus_charged"]
        assert F(gap["-3"]) > 0 > F(gap["3"])


def test_resolution_and_indefinite_controls():
    for a, b, c in product(range(-3, 4), repeat=3):
        semidefinite, _ = classify((a, b, c))
        assert semidefinite == all(
            a * x * x + b * y * y + c * (x + y) ** 2 >= 0
            for x, y in product(range(-6, 7), repeat=2)
        )
    assert replay() == (m.HERE / "resolution.json").read_text()
