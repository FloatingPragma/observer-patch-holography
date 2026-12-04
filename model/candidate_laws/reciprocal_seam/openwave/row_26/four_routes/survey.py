"""Range the four birth owners, then test a retarded link kernel in two closed intervals."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations

import networkx as nx
from sympy import Matrix

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..causal_stationarity.shared_birth_diamond import acquire_order, enrolled_graph
from ..signed_loop import require
from ..causal_stationarity.shared_birth_diamond import inventory, relay


def field_copy(data, arm):
    owners = data["ownerOffsetsInOrder"]
    edges = [tuple(e) for e in data["seamOffsetsInOrder"]]
    final = data["identicalReadingsAtRelease"]
    initial = {e: Q(v) for e, v in zip(edges, final["signedSeams"], strict=True)}
    stocks = dict(zip(owners, final["stockReadings"], strict=True))
    for gateway, signed, coin in zip(
        data["sourceGateways"], arm["word"], arm["completionCoins"], strict=True
    ):
        a, b = gateway["a"], gateway["b"]
        inputs = (6, 0) if signed > 0 else (0, 6)
        (delta,) = [
            t
            for t in repair_terms(*inputs)
            if (t.left, t.right, t.collar) == (4, 5, (coin, signed))
        ]
        flux = initial[(a, b)] if (a, b) in initial else -initial[(b, a)]
        (restored,) = [
            t
            for t in repair_terms(*inputs, flux - delta.flux)
            if (t.left, t.right, t.collar) == (4, 5, (coin, signed))
        ]
        require(
            restored.flux == flux and (stocks[a], stocks[b]) == (4, 5),
            "Different birth exit or seam",
        )
    return ElectricField(edges, initial), stocks


def transfer(field, stocks, route):
    receipts = []
    for a, b in zip(route, route[1:]):
        require(stocks[a] == 2 and stocks[b] != 2, "The material mark is ambiguous")
        t = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, t)
        stocks[a], stocks[b] = t.left, t.right
        require(
            stocks[b] == 2 and field.read(b, a) == -t.flux, "Missing reciprocal receipt"
        )
        receipts.append((a, b, t.left, t.right, str(t.flux)))
    return receipts


def range_panel(data, aperture, neighbors):
    graph = nx.from_edgelist(data["seamOffsetsInOrder"])
    require(
        all(
            b in neighbors(a).values() and a in neighbors(b).values()
            for a, b in graph.edges
        ),
        "Survey uses a missing physical seam",
    )
    owners = sorted({v for g in data["sourceGateways"] for v in (g["a"], g["b"])})
    donor = data["ownerOffsetsInOrder"][3]
    routes = {(a, b): nx.shortest_path(graph, a, b) for a, b in permutations(owners, 2)}
    # All measured shortest paths have length at most three. Verify that no
    # shortcut through an omitted enrolled station can beat the instrument.
    for (a, b), route in routes.items():
        if len(route) > 2:
            require(b not in neighbors(a).values(), "Direct exterior shortcut")
        if len(route) > 3:
            require(
                set(neighbors(a).values()).isdisjoint(neighbors(b).values()),
                "Two-leg exterior shortcut",
            )
    detour = data["ownerOffsetsInOrder"][:6]
    detour = [detour[0], *reversed(detour[1:])]
    plans = [*routes.values(), detour]
    first = None
    for arm in aperture["matchingReads"]:
        recorded = []
        for path in plans:
            f, s = field_copy(data, arm)
            pristine = f.divergence()
            require(
                s[donor] == 1
                and 2 not in s.values()
                and CHARGE_THIRDS[1] == CHARGE_THIRDS[2],
                "Ambiguous colour marker",
            )
            s[donor] = 2  # Equal-charge commissioned colour at the donor.
            stock0, flux0 = s.copy(), {e: f.read(*e) for e in graph.edges}
            load = nx.shortest_path(graph, donor, path[0])
            transfer(f, s, load)
            outbound = transfer(f, s, path)
            returned = transfer(f, s, path[::-1])
            transfer(f, s, load[::-1])
            require(
                s == stock0
                and pristine == f.divergence()
                and all(f.read(*e) == v for e, v in flux0.items()),
                "The probe did not reset",
            )
            recorded.append((outbound, returned))
        if first is None:
            first = recorded
        require(recorded == first, "A signed bin changes the survey")
    distances = Matrix(
        [[0 if a == b else len(routes[a, b]) - 1 for b in owners] for a in owners]
    )
    gram = Matrix(
        3,
        3,
        lambda i, j: Q(
            int(
                distances[0, i + 1] ** 2
                + distances[0, j + 1] ** 2
                - distances[i + 1, j + 1] ** 2
            ),
            2,
        ),
    )
    require(
        gram.is_positive_semidefinite and gram.rank() == 1,
        "Booked ranges no longer describe a line",
    )
    return {
        "owners": owners,
        "out_and_back_receipts_per_pair": (2 * distances).tolist(),
        "matched_birth_completions": len(aperture["matchingReads"]),
        "gram": gram.tolist(),
        "gram_rank": gram.rank(),
        "tetrahedron_squared_volume": str(gram.det() / 36),
        "same_endpoints_short_and_long_receipts": [
            len(first[list(routes).index((detour[0], detour[-1]))][0]) * 2,
            len(first[-1][0]) * 2,
        ],
        "detour": detour,
        "survey_routes": [
            {"path": p, "outward": out, "return": back}
            for p, (out, back) in zip(plans, first, strict=True)
        ],
    }


def link_kernel(row, birth):
    sources, ends = birth["inside"], birth["birth_endpoints"]
    _, order, records = acquire_order(row, sources, ends)
    counts = []
    peers = enrolled_graph(row)
    for home, interval in zip(sources, records["individual_events"], strict=True):
        events = set(interval)
        graph = nx.DiGraph()
        graph.add_nodes_from(events)
        graph.add_edges_from((a, b) for a, b in order if a in events and b in events)
        covers = nx.transitive_reduction(graph)
        panel = []
        for event in sorted(events):
            if event[0] == home:
                continue
            origin_links = [a for a, _ in covers.in_edges(event) if a[0] == home]
            # A relayed original source report is a different instrument from a direct causal link.
            sourced = any(a[0] == home for a in nx.ancestors(graph, event))
            panel.append(
                {
                    "receiver_event": event,
                    "source_links": origin_links,
                    "source_precedes": sourced,
                    "two_link_paths_from_source": sum(
                        a[0] == home
                        for middle in covers.predecessors(event)
                        for a in covers.predecessors(middle)
                    ),
                    "range_class": "neighbor"
                    if event[0] in peers(home).values()
                    else "beyond_neighbor",
                }
            )
        tally = Counter((p["range_class"], len(p["source_links"])) for p in panel)
        require(
            tally == {("neighbor", 1): 9, ("beyond_neighbor", 0): 6}
            and all(p["source_precedes"] for p in panel),
            "Unexpected link geometry",
        )
        counts.append(
            {
                "emitter": home,
                "covers": len(covers.edges),
                "events": len(events),
                "panel": panel,
            }
        )
    return counts


def transverse_control(row, birth):
    """A four-beacon aperture can return a positive volume. Add the other birth owner."""
    peers = enrolled_graph(row)
    beacons = [1597173417, 1597173410, 1597173469, 1597173470]
    other = birth["inside"][1]
    points = [*beacons, other]
    ranges = {}
    for orientation in ((0, 0), (0, 2), (2, 0), (2, 2)):
        source = dict(
            zip(
                birth["birth_endpoints"],
                (
                    orientation[0],
                    2 - orientation[0],
                    orientation[1],
                    2 - orientation[1],
                ),
                strict=True,
            )
        )

        def switched(a):
            links, r = row(a)
            if a in source:
                r = r.copy()
                r[0] = source[a]
            return links, r

        for a in points:
            readings, *_ = relay(
                a, inventory(a, peers, stop=6), switched, peers, lambda u, v: 0, stop=6
            )
            require(
                all(readings[x][2] == source[x] for x in source),
                "Beacon cannot compare the four openings",
            )
            ds = [readings[b][0] for b in points]
            require(
                a not in ranges or ds == ranges[a], "Opening changes a beacon range"
            )
            ranges[a] = ds
    m = Matrix([ranges[a] for a in points])
    require(m == m.T, "Two receivers disagree on the distance convention")
    gram = Matrix(
        4,
        4,
        lambda i, j: (m[0, i + 1] ** 2 + m[0, j + 1] ** 2 - m[i + 1, j + 1] ** 2) / 2,
    )
    control = gram[:3, :3]
    require(
        control.is_positive_definite and not gram.is_positive_semidefinite,
        "Different joint Euclidean survey",
    )
    return {
        "owners": points,
        "version_ranges": m.tolist(),
        "comparison_source_arms": 4,
        "four_beacon_gram": control.tolist(),
        "four_beacon_squared_volume": str(control.det() / 36),
        "joint_five_owner_gram_determinant": str(gram.det()),
        "five_owner_gram": gram.tolist(),
    }
