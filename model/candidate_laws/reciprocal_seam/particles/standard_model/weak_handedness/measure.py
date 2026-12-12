"""Adjacent and routed weak singlets. Compare actual dressed endpoint columns."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

import networkx as nx
import numpy as np

from ..quark_flavour.measure import (
    MANIFESTS,
    SOURCES,
    Meter,
    Q,
    Station,
    add,
    columns,
    enrollment,
    gateway,
    norm,
    require,
    words,
)
from .pulses import directional, intertwiners

HERE = Path(__file__).resolve().parent
WORD = tuple(words())


def direct_hosts(graph):
    """Adjacent trivalent pair, third trivalent centre, one exterior contact."""
    for a, b in sorted(tuple(sorted(e)) for e in graph.edges):
        if len(graph[a]) != 3 or len(graph[b]) != 3:
            continue
        for c in sorted(set(graph) - {a, b}):
            if len(graph[c]) != 3:
                continue
            for r in sorted(graph[c]):
                pairs = [
                    sorted(set(graph[x]) - {y}) for x, y in ((a, b), (b, a), (c, r))
                ]
                core = {a, b, c, *(i for pair in pairs for i in pair)}
                if (
                    len(core) == 9
                    and r not in core
                    and set(graph[r]) & core == {c}
                    and nx.is_connected(graph.subgraph(core))
                ):
                    yield a, b, c, r, pairs


class Adjacent(Station):
    def __init__(self, graph, meter, data, host):
        a, b, c, r, pairs = host
        self.centres = [a, b, c]
        self.pairs = pairs
        self.tips = [i for pair in pairs for i in pair]
        self.graph, self.meter, self.data = graph, meter, data
        self.edges = sorted(tuple(sorted(e)) for e in graph.edges)
        self.order = {e: i for i, e in enumerate(self.edges)}
        self.tree = nx.bfs_tree(
            graph.subgraph([a, b, c, r, *self.tips]), a, sort_neighbors=sorted
        ).to_undirected()
        self.cuts = [
            [(u, v) for u in region for v in graph[u] if v not in region]
            for region in [{x, *p} for x, p in zip(self.centres, pairs, strict=True)]
        ]

    def gradient(self, x):
        # Solve once per charge pattern, including all surrounding vacancies.
        q = np.array([Q[i] for i in x], dtype=object)
        require(sum(q) == 0, "Neutral preparation")
        phi = self.meter.exact @ q
        self.field = [int(phi[u] - phi[v]) for u, v in self.edges]
        self.audit(x, (0,) * len(self.edges))


def born(s, prepared, seams, send=()):
    """Coefficients have common denominator 4. Read products after both services."""
    x, flux, blank = prepared
    left, right = seams
    require(not blank and len(set(left + right)) == 4, "Disjoint fresh services")
    columns = [s.data["repair"][x[i]][x[j]] for i, j in seams]
    out = {}
    for terms in product(*columns):
        y, d = list(x), list(flux)
        coeff, collar = 1, ()
        for (i, j), term in zip(seams, terms, strict=True):
            k, sign = s.index(i, j)
            y[i], y[j] = term["left"], term["right"]
            d[k] += sign * term["changeThirds"]
            collar += (term["coin"], term["collar"])
            coeff *= term["amplitudeHalves"]
        obs = tuple(y), tuple(d), collar
        if send:
            obs = s.swap(obs, send)
        s.audit(*obs[:2])
        require(all(obs[0][t] == x[t] for t in s.tips), "Same tips")
        out[obs] = coeff
    require(len(out) == norm(out) == 16, "Both strict columns")
    return out


def forget_signs(out):
    return {(x, d, r[::2]): z for (x, d, r), z in out.items()}


def contrast(s, src, a, b, r, routes, path):
    """Measure odd swap parity and the balanced charged-current probe."""
    signed = Counter()
    for obs, z in src.items():
        add(signed, s.swap(obs, path), z)
    require(signed == {o: -z for o, z in src.items()}, "Odd pair")
    parity = {}
    for control in ("raw", "copy", "symmetric"):
        mix = Counter()
        for (x, d, rc), z in src.items():
            arm = x, d, rc + ((x[a],) if control == "copy" else ())
            weight = -z if control == "symmetric" and x[a] == 5 else z
            add(mix, arm, weight)
            add(mix, s.swap(arm, path), -weight)
        parity[control] = str(Fraction(norm(mix), 4 * norm(src)))
    require(parity == {"raw": "1", "copy": "1/2", "symmetric": "0"}, "Parity controls")
    common = Counter()
    for obs, z in src.items():
        for u in s.centres:
            add(common, s.swap(obs, routes[u]), z)
    require(not common, "Dark common port")
    branches = {l: {o: z for o, z in src.items() if o[0][r] == l} for l in (4, 5)}
    charges = Counter()
    for label, half in branches.items():
        other = s.transfer(half, r, label, detour=routes)
        require(
            norm(half) == 8
            and other == {o: -z for o, z in branches[9 - label].items()},
            "Transfer amplitude",
        )
        for x, d, rc in half:
            readings = tuple(
                2 + Q[x[u]] for u in (a, b, s.centres[(s.centres.index(b) + 1) % 3])
            )
            require(
                set(readings[:2]) == {2, -1} and sum(readings) == -Q[label], "Cut signs"
            )
            charges[str(readings)] += 1
    return {
        "core_raw_thirds_counts_of_16": dict(sorted(charges.items())),
        "odd_probability": parity,
        "common_port": "0",
        "common_flip_given_probe": "1/9",
    }


def orientations(s, host, word):
    a, b, c, r, _ = host
    seams = (a, b), (c, r)
    routes = {u: s.path(u, r) for u in s.centres}
    base = [0] * len(s.graph)
    for u, i in zip(s.tips, word, strict=True):
        base[u] = i
    base[a] = base[c] = 6
    zero = (0,) * len(s.edges)
    observed = {}
    for i, j in product(range(2), repeat=2):
        prepared = tuple(base), zero, ()
        for rev, pair in zip((i, j), seams, strict=True):
            if rev:
                prepared = s.swap(prepared, pair)
        x = prepared[0]
        # Reset only the opening field in the separate minimum-gradient arm.
        s.gradient(x)
        src = born(s, (x, zero, ()), seams)
        observed[i, j] = contrast(s, src, a, b, r, routes, (a, b))
        expected = 2 * (-1) ** i, 2 * (-1) ** j
        require({o[2][1::2] for o in src} == {expected}, "Retained collars")
        if not (i or j):
            original = src
            field = s.field.copy()
        else:
            s.field = field.copy()
            s.audit(*prepared[:2])
            corrected = born(s, prepared, seams)
            require(
                not set(original) & set(corrected)
                and forget_signs(original) == forget_signs(corrected),
                "Only collar signs distinguish dressed reversals at service output",
            )
        moved = Counter(
            (z[0][a], z[0][b], z[1][s.index(a, b)[0]] * s.index(a, b)[1]) for z in src
        )
        require(moved == {(4, 5, 3 * (1 - i)): 8, (5, 4, -3 * i): 8}, "Signed A flux")
    require(all(t == observed[0, 0] for t in observed.values()), "Four orientations")
    return observed[0, 0]


def controls(s, host):
    """A pre-service swap and the same strict service without colour at the tips."""
    a, b, c, r, _ = host
    active = (a, b, c, r)
    remote = sorted(
        set(s.graph) - set(active) - set().union(*(set(s.graph[u]) for u in active))
    )[:6]
    outputs = []
    for sites in (s.tips, remote):
        x = [0] * len(s.graph)
        x[a] = x[c] = 6
        for u, i in zip(sites, WORD[0], strict=True):
            x[u] = i
        if sites == remote:
            # Keep each owner's facing-sum audit. No colour aperture is present.
            s.centres = []
            s.cuts = []
        s.gradient(x)
        prepared = tuple(x), (0,) * len(s.edges), ()
        exchanged = s.swap(prepared, (a, b))
        s.audit(*exchanged[:2])
        require(exchanged[0][a] != prepared[0][a], "Distinct input loads")
        require(
            Fraction(norm({prepared: 1, exchanged: -1}), 4) == Fraction(1, 2),
            "Opening swap",
        )
        src = born(s, prepared, ((a, b), (c, r)))
        outputs.append(
            {
                (tuple(y[t] for t in active), d, collar): z
                for (y, d, collar), z in src.items()
            }
        )
    require(outputs[0] == outputs[1], "Same weak products, increments and collars")
    return {
        "opening_odd": "1/2",
        "bare_colour_compensation": remote,
        "matching_output_terms": len(outputs[0]),
    }


def direct(graph, meter, data):
    hosts = list(direct_hosts(graph))
    require(len(hosts) == 537, "Host census")
    for n, host in enumerate(hosts):
        s = Adjacent(graph, meter, data, host)
        for word in WORD if n == 0 else WORD[:1]:
            reading = orientations(s, host, word)
            if not n and word == WORD[0]:
                expected = reading
                a, b, c, r, pairs = host
                first = {
                    "centres": [a, b, c],
                    "probe": r,
                    "tips": pairs,
                    "routes_to_probe": [s.path(u, r) for u in s.centres],
                }
            require(reading == expected, "Common comparison")
    return {
        "host_count": len(hosts),
        "host_tuples_sha256": sha256(json.dumps(hosts).encode()).hexdigest(),
        "first": first,
        "first_controls": controls(Adjacent(graph, meter, data, hosts[0]), hosts[0]),
        "words_first": len(WORD),
        "words_each_other": 1,
        "independent_orientations_per_word": 4,
        "dressed_opposites_per_word": 3,
        "readings": expected,
    }


def routed(graph, meter, data):
    prior = json.loads((HERE.parent / "quark_flavour/readings.json").read_text())
    inputs = json.loads((SOURCES / "readings.json").read_text())
    detectors = json.loads((SOURCES / "native-detector.json").read_text())
    require(
        all(
            src["level1_manifest_sha256"] == MANIFESTS["level1"]
            for src in (prior, inputs, detectors)
        ),
        "Release",
    )
    trials = {}
    for name, packing in inputs["packings"].items():
        for arm, examples in packing["comparisons"].items():
            key = (
                "neutral" if arm == "neutral" else str(packing["vacant_spectators"][0])
            )
            source = examples[key]["star_envelopes"]["joined"]
            label = name + "_" + arm
            s = Station(
                graph,
                meter,
                data,
                packing,
                arm,
                source,
                detectors["sources"][name][arm],
            )
            a, b, c = s.ordering
            twin = prior["preparations"][label]["twin_birth"]
            t = s.missing[s.i]
            r = twin["other_strict_seam"][1]
            routes = dict(zip(s.centres, twin["probe_routes"], strict=True))
            send = twin["first_tip_to_second"]
            tree = s.tree.copy()
            if not tree.has_edge(c, r):
                tree.remove_edge(*nx.shortest_path(tree, c, r)[:2])
                tree.add_edge(c, r)
            require(
                all(
                    p == nx.shortest_path(tree, p[0], p[-1])
                    for p in [*routes.values(), send]
                ),
                "Matching paths",
            )
            require(
                nx.is_tree(tree) and tree.has_edge(a, t) and tree.has_edge(c, r),
                "Routed support",
            )
            initial = s.seed.copy()
            for u in (*s.centres, *s.probes[:2]):
                initial[u] = 0
            initial[t] = initial[r] = 6
            d = [0] * len(s.edges)
            origins = [u for u in (*s.centres, s.probes[0]) if s.q[u] == -3]
            for u, v in zip(origins, (t, r), strict=True):
                for l, h in pairwise(nx.shortest_path(tree, u, v)):
                    k, sign = s.index(l, h)
                    d[k] += sign * 3
            for word in WORD:
                for u, i in zip(s.tips, word, strict=True):
                    initial[u] = i
                original = tuple(initial), tuple(d), ()
                dressed = s.swap(original, (a, t))
                for incoming in (original, dressed):
                    s.audit(*incoming[:2])
                before = born(s, original, ((a, t), (c, r)), send)
                after = born(s, dressed, ((a, t), (c, r)), send)
                require(
                    {
                        (x, f, (i, -h, j, w)): z
                        for (x, f, (i, h, j, w)), z in before.items()
                    }
                    == after,
                    "A collar flips alone",
                )
                reading = contrast(
                    s, after, a, b, r, routes, nx.shortest_path(tree, a, b)
                )
            trials[label] = {
                "centres": [a, b, c],
                "send": send,
                "probe": r,
                "readings": reading,
            }
    return trials


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    graph = enrollment(args.archive)
    data = columns(args.ldc)
    meter = Meter(graph)
    mouths = gateway.mouths(
        args.archive, {u for u in graph if len(graph[u]) == 3}, graph
    )
    report = {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": MANIFESTS["level1"],
        "mouths_sha256": gateway.SPHERE,
        "protocol_sha256": {
            n: sha256((HERE / n).read_bytes()).hexdigest()
            for n in ("PROTOCOL.md", "DIRECT.md")
        },
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "owners": len(graph),
        "seams": len(graph.edges),
        "direct": direct(graph, meter, data),
        "routed": routed(graph, meter, data),
        "internal": intertwiners(data),
        "turns": directional(mouths),
    }
    text = json.dumps(report, indent=2) + "\n"
    file = HERE / "readings.json"
    if args.write:
        file.write_text(text)
    else:
        require(text == file.read_text(), "Reproduced receipt")
    print(report["direct"]["host_count"], "adjacent,", len(report["routed"]), "routed")


if __name__ == "__main__":
    main()
