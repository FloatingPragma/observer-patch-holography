"""Coherent charge transfer with the tagged colour pairs on the enrolled sphere."""

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q
from ....electric import repair_terms, swap_term
from ....openwave.row_13.released_field.complete_sphere import (
    MANIFESTS,
    Meter,
    enrollment,
    require,
)
from . import gateway, twin

HERE = Path(__file__).resolve().parent
SOURCES = HERE.parents[2] / "openwave/row_13/recovered_constituents"
UP, DOWN = 4, 5


def columns(ldc):
    data = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "columns.mjs")] + ([str(ldc)] if ldc else [])
        )
    )
    for a, b in product(range(7), repeat=2):
        for op, terms in [
            ("repair", repair_terms(a, b)),
            ("exchange", [swap_term(a, b)]),
            ("withhold", [swap_term(a, a)]),
        ]:
            expected = [
                {
                    "left": t.left,
                    "right": b if op == "withhold" else t.right,
                    "changeThirds": t.flux,
                    "amplitudeHalves": int(2 * t.amplitude),
                    "coin": t.collar[0] if t.collar else None,
                    "collar": t.collar[1] if t.collar else None,
                }
                for t in terms
            ]
            require(data[op][a][b] == expected, f"Collider {op} {a} {b}")
    return data


def words():
    """Three antisymmetric colour pairs in their joint singlet."""
    for missing in permutations((1, 2, 3)):
        for flips in product((0, 1), repeat=3):
            yield tuple(
                x
                for i, rev in zip(missing, flips, strict=True)
                for x in sorted({1, 2, 3} - {i}, reverse=bool(rev))
            )


def norm(ensemble):
    return sum(x * x for x in ensemble.values())


def add(out, key, weight):
    out[key] += weight
    if not out[key]:
        del out[key]


def path_edges(path):
    return list(pairwise(path))


class Station:
    def __init__(self, graph, meter, data, packing, arm, source, detector):
        self.graph, self.meter, self.data = graph, meter, data
        self.edges = sorted(tuple(sorted(e)) for e in graph.edges)
        self.order = {e: k for k, e in enumerate(self.edges)}
        self.forward = arm == "neutral"
        self.incoming = UP if self.forward else DOWN
        self.outgoing = DOWN if self.forward else UP
        self.probes = packing["vacant_spectators"]
        self.centres = source["mothers"]
        self.missing = source["missing_colours"]
        self.pairs = detector["retained_colour_pairs"]
        self.tips = [u for pair in self.pairs for u in pair]
        self.raw = detector["raw_facing_cut_sums"]
        require(
            self.centres == detector["mother_observers"]
            and all(
                set(g) == set(graph[c]) - {t}
                for g, c, t in zip(self.pairs, self.centres, self.missing, strict=True)
            ),
            "Recovered labels",
        )
        self.i = self.raw.index(Q[self.incoming] + 2)
        self.ordering = self.centres[self.i :] + self.centres[: self.i]
        a, _, _ = self.ordering
        self.tree = nx.bfs_tree(graph, a, sort_neighbors=sorted).to_undirected()
        self.seed = [0] * len(graph)
        for c in packing["centres"]:
            self.seed[c] = DOWN
            for idx, u in enumerate(sorted(graph[c]), start=1):
                self.seed[u] = idx
        for u in self.missing + source["missing_weaks"]:
            self.seed[u] = 0
        self.seed[self.probes[0]], self.seed[self.probes[1]] = self.incoming, UP
        self.q = [Q[x] for x in self.seed]
        phi = meter.exact @ np.array(self.q, dtype=object)
        self.field = [int(phi[left] - phi[r]) for left, r in self.edges]
        require(
            sum(self.q) == 0
            and F(sum(x * x for x in self.field), 18 * meter.den**2)
            == F(source["absolute_work"]),
            "Initial calibrated work",
        )
        self.apertures = [
            {c, *pair} for c, pair in zip(self.centres, self.pairs, strict=True)
        ]
        self.cuts = [
            [(u, v) for u in region for v in graph[u] if v not in region]
            for region in self.apertures
        ]
        self.audit(tuple(self.seed), (0,) * len(self.edges))

    def index(self, u, v):
        return (self.order[u, v], 1) if u < v else (self.order[v, u], -1)

    def audit(self, stocks, delta):
        """Two signed readings on each seam, in units of 1 / meter.den raw thirds."""
        current = {}
        for (left, r), base, change in zip(self.edges, self.field, delta, strict=True):
            current[left, r] = base + self.meter.den * change
            current[r, left] = -current[left, r]
        require(
            all(
                sum(current[u, v] for v in self.graph[u]) == Q[x] * self.meter.den
                for u, x in enumerate(stocks)
            ),
            "Gauss on all owners",
        )
        for c, cut in zip(self.centres, self.cuts, strict=True):
            require(
                sum(current[e] for e in cut) == (2 + Q[stocks[c]]) * self.meter.den,
                "Pair cut",
            )

    def path(self, a, b):
        return tuple(nx.shortest_path(self.tree, a, b))

    def swap(self, obs, path):
        x, flux, collar = obs
        v, d = list(x), list(flux)
        p = path_edges(path)
        for a, b in p + p[:-1][::-1]:
            (t,) = self.data["exchange"][v[a]][v[b]]
            v[a], v[b] = t["left"], t["right"]
            i, s = self.index(a, b)
            d[i] += s * t["changeThirds"]
        a, b = path[0], path[-1]
        y, e = list(x), list(flux)
        y[a], y[b] = x[b], x[a]
        for left, r in p:
            i, s = self.index(left, r)
            e[i] += s * (Q[x[b]] - Q[x[a]])
        require(v == y and d == e, "Return the gateways and compare every seam")
        return tuple(v), tuple(d), collar

    def prepare(self, word, fill, strict):
        x = self.seed.copy()
        for u, label in zip(self.tips, word, strict=True):
            x[u] = label
        if fill:
            for u in self.centres:
                x[u] = x[u] or UP
        d = [0] * len(self.edges)
        if not strict:
            return {(tuple(x), tuple(d), ()): 1}
        a, b, _ = self.ordering
        t = self.missing[self.i]
        # Move exactly one initial negative unit to the double at the free tip.
        lower = b if self.forward else a
        require(x[lower] == DOWN and x[t] == 0 and {x[a], x[b]} == {UP, DOWN}, "Seed")
        x[a], x[b], x[t] = 0, 0, 6
        for left, r in path_edges(self.path(lower, t)):
            k, sign = self.index(left, r)
            d[k] += sign * 3
        out = {}
        for term in self.data["repair"][x[a]][x[t]]:
            v, change = x.copy(), d.copy()
            v[a], v[t] = term["left"], term["right"]
            k, sign = self.index(a, t)
            change[k] += sign * term["changeThirds"]
            obs = self.swap(
                (tuple(v), tuple(change), (term["coin"], term["collar"])),
                self.path(t, b),
            )
            self.audit(*obs[:2])
            out[obs] = term["amplitudeHalves"]
        require(norm(out) == 4 and len(out) == 4, "All strict branches")
        return out

    def transfer(
        self,
        source,
        probe,
        incoming,
        *,
        tag=False,
        detour=None,
        electric=False,
        addresses=None,
    ):
        """Omit one common factor 1/3 per postselected balanced path comparison."""
        out = Counter()
        alt = detour or {}
        for (x, d, receipt), coeff in source.items():
            require(x[probe] == incoming, "Probe calibration")
            for u in self.centres if addresses is None else addresses:
                path = alt.get(u, self.path(u, probe))
                obs = self.swap((x, d, receipt + ((u,) if tag else ())), path)
                y, _flux, _ = obs
                if Q[y[probe]] != Q[incoming] and (
                    electric or y[probe] == UP + DOWN - incoming
                ):
                    require(
                        Q[y[u]] - Q[x[u]] == Q[incoming] - Q[y[probe]],
                        "Charge exchange",
                    )
                    add(out, obs, coeff)
        return dict(out)

    def compare(self, word, full):
        probe, fresh = self.probes[:2]
        a, b, c = self.ordering
        sharp = self.prepare(word, True, False)
        bare = self.prepare(word, False, False)
        strict = self.prepare(word, True, True)
        changed = {obs: abs(k) for obs, k in strict.items()}
        leaked = {(x, d, r + (x[a],)): k for (x, d, r), k in strict.items()}

        def first(src, **kw):
            return self.transfer(src, probe, self.incoming, **kw)

        def rates(src, **kw):
            after = first(src, **kw)
            p = F(norm(after), 9 * norm(src))
            if not self.forward:
                return [str(p)]
            twice = self.transfer(after, fresh, UP, tag=kw.get("tag", False))
            return [str(p), str(F(norm(twice), 81 * norm(src)))]

        results = {
            "sharp_upper": rates(sharp),
            "vacant_electric_only": rates(bare, electric=True),
            "vacant_with_weak_readout": rates(bare),
            "strict": rates(strict),
            "strict_first_outcome_copied": rates(leaked),
            "strict_routes_copied": rates(strict, tag=True),
            "symmetric_repair_control": rates(changed),
        }
        for key, expected in [
            ("sharp_upper", ["2/9", "4/81"]),
            ("strict", ["1/9", "0"]),
            ("strict_first_outcome_copied", ["2/9", "4/81"]),
            ("strict_routes_copied", ["2/9", "2/81"]),
            ("symmetric_repair_control", ["1/3", "8/81"]),
        ]:
            require(results[key] == expected[: 1 + self.forward], key)
        require(
            results["vacant_electric_only"] == results["sharp_upper"]
            and results["vacant_with_weak_readout"]
            == (results["sharp_upper"] if self.forward else ["0"]),
            "Vacancy",
        )
        # Same initial collar and electric reference in all three rotations.
        variants = [strict] + [
            {self.swap(obs, self.path(c, u)): k for obs, k in strict.items()}
            for u in [a, b]
        ]
        gram = [
            [sum(v * y.get(t, 0) for t, v in x.items()) for y in variants]
            for x in variants
        ]
        require(
            gram == [[4, 2, 2], [2, 4, -2], [2, -2, 4]]
            and all(
                abs(gram[i][j]) == (4 if i == j else 2)
                for i, j in product(range(3), repeat=2)
            ),
            "Overlapping assignments",
        )
        for src, unpaired in zip(variants, [c, a, b], strict=True):
            selected = first(src)
            # Gateway and colour restoration, spectator's weak identity, all
            # 105 oriented fluxes and the collar match the one-site transfer.
            require(
                selected == first(src, addresses=[unpaired])
                and norm(selected) == norm(src),
                "The paired centres cancel",
            )
            require(first(src, addresses=[]) == {}, "Idle cannot move the charge")
            require(
                self.transfer(selected, probe, self.outgoing) == src, "Inverse current"
            )
            for x, d, _ in selected:
                self.audit(x, d)
                require(tuple(x[u] for u in self.tips) == word, "Same six colours")
            if self.forward:
                require(self.transfer(selected, fresh, UP) == {}, "Doublet endpoint")
        if full:
            # Route a paired centre over a different path. Same final charges,
            # possible nonzero electric loop even without a copied path pointer.
            for u in [a, b]:
                ordinary = self.path(u, probe)
                for path in nx.shortest_simple_paths(self.graph, u, probe):
                    if tuple(path) != ordinary:
                        alt = {u: tuple(path)}
                        q = rates(strict, detour=alt)
                        require(q[0] == "2/9", "The detour distinguishes the two paths")
                        for x, d, _ in first(strict, detour=alt):
                            self.audit(x, d)
                        return results, gram, {"owner": u, "path": path, "rates": q}
        return results, gram, None

    def placement(self):
        """Compare the three missing-tip orientations of the first recovered pair."""
        c = self.centres[0]
        tips = sorted(self.graph[c])
        q = self.q.copy()
        q[self.probes[0]] = 0
        q[self.centres[1]], q[self.centres[2]] = -3, 0

        def work(tip, probe):
            x = q.copy()
            for u in tips:
                x[u] = int(u != tip)
            x[c] = -3 if probe is None else 0
            if probe is not None:
                x[probe] = -3
            require(sum(x) == 0, "Matched compensator")
            return self.meter.work(
                (
                    [u for u in self.graph if x[u] == 1],
                    [u for u in self.graph if x[u] == -3],
                )
            )

        lower = [work(t, None) for t in tips]
        upper = {p: [work(t, p) for t in tips] for p in self.probes}

        def rank(ws):
            return tuple(sorted(tips, key=dict(zip(tips, ws, strict=True)).get))

        require(
            all(len(set(ws)) == 3 for ws in [lower, *upper.values()]), "Check for ties"
        )
        spans = [tuple(w - ws[0] for w in ws) for ws in upper.values()]
        orders = Counter(rank(ws) for ws in upper.values())
        changed = [
            (i, j)
            for i, j in combinations(range(3), 2)
            if len({int(ws[i] > ws[j]) for ws in upper.values()}) > 1
        ]
        return {
            "mother": c,
            "omitted_tips": tips,
            "lower_work": list(map(str, lower)),
            "lower_order": list(rank(lower)),
            "upper_order_counts": [
                {"order": list(k), "n": n} for k, n in sorted(orders.items())
            ],
            "upper_spacing_profiles": len(set(spans)),
            "lower_to_upper_rank_maps": [
                {
                    "lower_index_in_upper_order": [k.index(t) for t in rank(lower)],
                    "compensators": n,
                }
                for k, n in sorted(orders.items())
            ],
            "order_reversals": [[tips[i], tips[j]] for i, j in changed],
            "upper_work_by_spectator": {
                str(p): list(map(str, ws)) for p, ws in upper.items()
            },
        }

    def run(self):
        entries = list(words())
        require(len(set(entries)) == 48, "Colour branch count")
        result, gram, detour = self.compare(entries[0], True)
        for w in entries[1:]:
            require(self.compare(w, False)[:2] == (result, gram), "Colour dependence")
        a, b, _ = self.ordering
        return {
            "centres": self.centres,
            "colour_pairs": self.pairs,
            "raw_initial": self.raw,
            "strict_seam": [a, self.missing[self.i]],
            "tip_to_second": self.path(self.missing[self.i], b),
            "third_centre": self.ordering[-1],
            "probe": self.probes[0],
            "fresh_probe_if_raising": self.probes[1] if self.forward else None,
            "paths_to_probe": [self.path(u, self.probes[0]) for u in self.centres],
            "strict_assignment_gram_times_four": gram,
            "probabilities": result,
            "non_tree_first_path_control": detour,
            "twin_birth": twin.compare(self, entries, norm, add),
            "vacancy_label": self.placement(),
            "aperture": gateway.transfer(self, entries),
        }


def measure(archive, ldc):
    graph = enrollment(archive)
    meter = Meter(graph)
    data = columns(ldc)
    recovered = json.loads((SOURCES / "readings.json").read_text())
    detectors = json.loads((SOURCES / "native-detector.json").read_text())
    require(
        recovered["level1_manifest_sha256"]
        == MANIFESTS["level1"]
        == detectors["level1_manifest_sha256"],
        "Manifest",
    )
    trials = {}
    for name, packing in recovered["packings"].items():
        for arm, examples in packing["comparisons"].items():
            key = (
                "neutral" if arm == "neutral" else str(packing["vacant_spectators"][0])
            )
            source = examples[key]["star_envelopes"]["joined"]
            detector = detectors["sources"][name][arm]
            station = Station(graph, meter, data, packing, arm, source, detector)
            trials[name + "_" + arm] = station.run()
    return {
        "release": recovered["release"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "owners": len(graph),
        "seams": len(graph.edges),
        "retained_colour_words_per_source": 48,
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "followup_sha256": sha256((HERE / "PAIR.md").read_bytes()).hexdigest(),
        "gateway_protocol_sha256": sha256(
            (HERE / "GATEWAYS.md").read_bytes()
        ).hexdigest(),
        "contacts": gateway.comparison(
            archive, {u for row in trials.values() for u in row["centres"]}, graph
        ),
        "rates": "Joint plus port and probe flip. Second entry, when present, requires both positive raises.",
        "preparations": trials,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = measure(args.archive, args.ldc)
    filename = HERE / "readings.json"
    txt = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    if args.write:
        filename.write_text(txt)
    else:
        require(txt == filename.read_text(), "Different receipt")
    for label, row in report["preparations"].items():
        v = row["vacancy_label"]
        print(
            label,
            row["probabilities"]["strict"],
            v["upper_spacing_profiles"],
            v["upper_order_counts"],
        )


if __name__ == "__main__":
    main()
