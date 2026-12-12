"""Two disjoint strict births. The tip of the second is the observing probe."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise, product

import networkx as nx

from ....openwave.row_13.released_field.complete_sphere import require


def compare(station, words, norm, add):
    s = station
    a, b, c = s.ordering
    tip = s.missing[s.i]
    receiver = s.missing[s.centres.index(c)]
    tree = s.tree.copy()
    if not tree.has_edge(c, receiver):
        old = nx.shortest_path(tree, c, receiver)
        tree.remove_edge(*old[:2])
        tree.add_edge(c, receiver)
    require(nx.is_tree(tree) and tree.has_edge(a, tip), "Common tree")
    routes = {u: tuple(nx.shortest_path(tree, u, receiver)) for u in s.centres}
    send = tuple(nx.shortest_path(tree, tip, b))
    initial = s.seed.copy()
    for u in (*s.centres, *s.probes[:2]):
        initial[u] = 0
    initial[tip] = initial[receiver] = 6
    d = [0] * len(s.edges)
    sources = [u for u in (*s.centres, s.probes[0]) if s.q[u] == -3]
    for u, t in zip(sources, (tip, receiver), strict=True):
        path = nx.shortest_path(tree, u, t)
        for v, w in pairwise(path):
            k, sign = s.index(v, w)
            d[k] += sign * 3
    s.audit(initial, d)

    def prepare(word, sign_control=False):
        out = {}
        for first, second in product(s.data["repair"][0][6], repeat=2):
            x = initial.copy()
            for u, value in zip(s.tips, word, strict=True):
                x[u] = value
            change, coeff, receipt = d.copy(), 1, ()
            for u, t, term in [(a, tip, first), (c, receiver, second)]:
                k, sign = s.index(u, t)
                x[u], x[t] = term["left"], term["right"]
                change[k] += sign * term["changeThirds"]
                coeff *= term["amplitudeHalves"]
                receipt += (term["coin"], term["collar"])
            obs = s.swap((tuple(x), tuple(change), receipt), send)
            s.audit(*obs[:2])
            require(tuple(obs[0][u] for u in s.tips) == word, "The six tips")
            out[obs] = (
                -coeff if sign_control and second["amplitudeHalves"] == -1 else coeff
            )
        require(len(out) == 16 and norm(out) == 16, "Both repair columns")
        return out

    def common_port(src, *, tag_probe=False, tag_route=False, idle=False):
        out = Counter()
        for (x, delta, r), coeff in src.items():
            for u in s.centres:
                record = (
                    r
                    + ((x[receiver],) if tag_probe else ())
                    + ((u,) if tag_route else ())
                )
                arm = x, delta, record
                add(out, arm if idle else s.swap(arm, routes[u]), coeff)
        return str(Fraction(norm(out), 9 * norm(src)))

    for w in words:
        src = prepare(w)
        halves = {
            label: {obs: z for obs, z in src.items() if obs[0][receiver] == label}
            for label in (4, 5)
        }
        for label, branch in halves.items():
            require(norm(branch) == 8, "Probe prior")
            to_other = s.transfer(branch, receiver, label, detour=routes)
            require(
                to_other == {obs: -z for obs, z in halves[9 - label].items()},
                "Transfer to the other born branch with a minus sign",
            )
            for x, _, _ in branch:
                require(
                    sum(2 + (0 if x[u] == 4 else -3) for u in s.centres)
                    == (0 if label == 4 else 3),
                    "Core charge and probe",
                )
        rates = {
            "unread_initial_probe": common_port(src),
            "initial_probe_copied": common_port(src, tag_probe=True),
            "route_copied": common_port(src, tag_route=True),
            "second_sign_reversed": common_port(prepare(w, sign_control=True)),
            "all_idle": common_port(src, idle=True),
        }
        require(
            list(rates.values()) == ["0", "2/9", "1/3", "4/9", "1"], "Full common port"
        )
    return {
        "other_strict_seam": [c, receiver],
        "first_tip_to_second": send,
        "probe_routes": [routes[u] for u in s.centres],
        "native_branches": len(src),
        "probe_priors": {"upper_core_0": "1/2", "lower_core_plus_3": "1/2"},
        "common_port_and_flip_given_initial_probe": "1/9",
        "unscaled_flip_over_partner_amplitude": -1,
        "common_port_summed_over_final_probe": rates,
    }
