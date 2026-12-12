"""Two layouts, three companion locations, common exterior and all radiative waits."""

import json
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import networkx as nx
import numpy as np

from ..camera_release import measure as cam
from ..transfer_clock import read
from .network import resistance, require
from .model import (
    PAIRS,
    UNIT,
    CROSS,
    interval,
    mixed,
    outer,
    range_mixed,
    moments,
    certificate,
    universal,
)

HERE = Path(__file__).resolve().parent
CLOCK = read.HERE / "clock.json"


def charge_records():
    basis = read.BASIS.read_bytes()
    receipt = CLOCK.read_bytes()
    raw = json.loads(basis)
    clocks = json.loads(receipt)
    require(
        sha256(basis).hexdigest() == read.PIN == clocks["camera_record_sha256"],
        "charge source",
    )
    require(
        raw["manifest_sha256"] == read.M == clocks["manifest_sha256"]
        and raw["run"] == "level202-r7904",
        "manifest",
    )
    owners = cam.camera.load_camera()
    g = cam.inventory(owners)
    sites = raw["layouts"][0]["sites"]
    nodes = nx.node_connected_component(g, sites[0])
    graph = g.subgraph(nodes).copy()
    require(len(nodes) == 890 and graph.number_of_edges() == 1148, "survey size")
    # The original camera verifies that a missing slot goes to an owner
    # outside the survey. Give each such slot a distinct unit edge to
    # one common vertex, even granting every optional missing enrolment.
    low = nx.MultiGraph(graph)
    for v in graph:
        a = owners[v]
        require(len(a.peers) == len(a.services) == 3, "three slots")
        for u, status in zip(a.peers, a.services, strict=True):
            if u is None:
                low.add_edge(v, -2)
            elif status >> 4 != 3:
                require(
                    graph.has_edge(v, u) and v in owners[u].peers, "reciprocal peer"
                )
    require(max(dict(low.degree(nodes)).values()) <= 3, "degree")
    data = dict(
        release=raw["release"],
        run=raw["run"],
        manifest_sha256=read.M,
        camera_sha256=read.PIN,
        clock_sha256=sha256(receipt).hexdigest(),
        component=len(nodes),
        edges=graph.number_of_edges(),
        unknown_slots=low.degree(-2),
        scale=UNIT,
        minimum=str(universal()),
        layouts=[],
    )
    for w, h in zip(raw["layouts"], clocks["layouts"], strict=True):
        sites = w["sites"]
        probes = [k[0] for k in h["probes"]]
        require(
            sites == h["sites"] and len(probes) == 3 and probes[0] == w["probe"],
            "same addresses",
        )
        require(
            set(sites + probes) <= nodes
            and nx.is_connected(graph.subgraph(sites[3:6])),
            "aperture",
        )
        rlo = resistance(low, sites + probes)
        rhi = resistance(graph, sites + probes)
        require(all(rlo[k] <= v for k, v in rhi.items()), "resistance brackets")
        data["layouts"].append(panel(w, h, graph, sites, probes, rlo, rhi))
    data["cross_layout"] = comparison(low, graph, data["layouts"])
    return data


def comparison(low, graph, layouts):
    """Use one common additive charge convention on both layouts and all probes."""
    a, b = layouts
    probes = [row["probe"] for row in a["probes"]]
    require(probes == [row["probe"] for row in b["probes"]], "same probes")
    union = sorted(set(a["sites"] + b["sites"]))
    require(len(union) == 10, "one substituted position")
    terminals = union + probes
    lower = resistance(low, terminals)
    upper = resistance(graph, terminals)

    def gram(r, p, order):
        def cost(i, j):
            if i == j:
                return F()
            return r[i, j] if (i, j) in r else r[j, i]

        return np.array(
            [[(cost(i, p) + cost(j, p) - cost(i, j)) / 2 for j in order] for i in order]
        )

    means, (N, P) = moments()
    out = []
    for i, same in enumerate(layouts):
        other = layouts[1 - i]
        here = same["sites"]
        sites = here + sorted(set(union) - set(here))
        Z = np.full((10, 10), F())
        Z[:9, :9] = N - P
        for u, v, t in zip(here, other["sites"], means[1], strict=True):
            h, k = sites.index(u), sites.index(v)
            Z[h, h] += t
            Z[k, k] -= t
        bank = []
        for p in probes:
            bounds = certificate(
                Z, gram(lower, p, sites), gram(upper, p, sites), CROSS[i]
            )
            require(bounds[1] < -F(1, 50), "common offset")
            bank.append(interval(bounds))
        out.append(bank)
    return out


def matrix(sites, probes, r):
    R = np.full((9, 9), F())
    for i, j in PAIRS:
        R[i, j] = R[j, i] = r[sites[i], sites[j]]
    vectors = {p: np.array([r[i, p] for i in sites], dtype=object) for p in probes}
    return R, vectors


def grounded(R, r):
    return (r[:, None] + r[None, :] - R) / 2


def panel(w, h, graph, sites, probes, rlo, rhi):
    m, (N, P) = moments()
    for j, key in enumerate(("N", "P")):
        require(list(map(str, m[j])) == w[key]["mean_e"], "charge witness")
    T = graph.subgraph(sites)
    tree = np.array(
        [[F(nx.shortest_path_length(T, i, j)) for j in sites] for i in sites]
    )
    A, L = matrix(sites, probes, rlo)
    B, H = matrix(sites, probes, rhi)
    joint = range_mixed(N - P, A, B)
    individual = [range_mixed(m, A, B) for m in [N, P]]
    require(all(i[0] > 0 for i in individual), "nonnegative interactions")
    require(joint[0] >= universal() > 0 and joint[1] < 1, "pair interval")
    # Classical multiplication of the one-owner means gives a different response.
    contrast = range_mixed(np.outer(m[0], m[0]) - np.outer(m[1], m[1]), A, B)
    port = []
    for p in probes:
        # The opening uses the actual camera tree, before any circulation is removed.
        t = graph.subgraph(sites + [p])
        require(nx.is_tree(t), "opening")
        paths = [F(nx.shortest_path_length(t, i, p)) for i in sites]
        static_transfer = mixed(P - N, tree) + outer(m[1], paths)
        measured = F(h["banks"][str(p)]["mean_P_minus_N"])
        require(static_transfer == measured, "one-record contrast")
        missing = certificate(N - P, grounded(A, L[p]), grounded(B, H[p]))
        require(missing[1] < -F(26, 1000), "whole ordering")
        port.append(
            dict(
                probe=p,
                clock_P_minus_N=str(measured),
                tree_return=str(outer(m[1], paths)),
                gradient_return=interval((outer(m[1], L[p]), outer(m[1], H[p]))),
                gradient_N_minus_P=interval(missing),
            )
        )
    return dict(
        sites=sites,
        tree_pair_N_minus_P=str(mixed(N - P, tree)),
        gradient_pair_N_minus_P=interval(joint),
        gradient_N_P=[interval(x) for x in individual],
        means_control=interval(contrast),
        probes=port,
        resistance_bounds=[
            [i, j, *interval((rlo[i, j], rhi[i, j]))]
            for i, j in combinations(sites + probes, 2)
        ],
    )


if __name__ == "__main__":
    data = charge_records()
    for w in data["layouts"]:
        print(
            w["gradient_pair_N_minus_P"],
            w["means_control"],
            [p["gradient_N_minus_P"] for p in w["probes"]],
        )
