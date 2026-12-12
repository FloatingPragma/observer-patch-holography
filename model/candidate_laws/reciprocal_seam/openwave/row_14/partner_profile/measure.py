"""Signed electric cuts, fluctuation work and the compensating probe on two repairs."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

import networkx as nx

from ....electric import CHARGE_THIRDS as Q
from ....particles.standard_model.quark_flavour import measure as weak
from ...row_13.released_field.complete_sphere import (
    MANIFESTS,
    Meter,
    enrollment,
    require,
)
from ...row_13.released_field.frozen_aperture import Aperture, closed_rims

HERE = Path(__file__).resolve().parent
AB = 1557806850, 1557806862
DESIGN = sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()


def orient(u, v):
    return ((u, v), 1) if u < v else ((v, u), -1)


def compare(facing):
    require(all(facing[v, u] == -z for (u, v), z in facing.items()), "Facing signs")


def boundary(facing, region):
    return sum(z for (u, v), z in facing.items() if u in region and v not in region)


def connected(g, roots=None):
    """All nine-site targets with direct AB and CP repairs, using enrolments alone."""
    for a, b in [roots] if roots else sorted(g.edges):
        if g.degree(a) != 3 or g.degree(b) != 3:
            continue
        head = set(g[a]) | set(g[b])
        if len(head) != 6:
            continue
        for c in sorted(g):
            if g.degree(c) != 3 or head.intersection({c, *g[c]}):
                continue
            for p in sorted(g[c]):
                if set(g[p]).intersection(head | set(g[c])):
                    continue
                if nx.is_connected(g.subgraph(head | {c} | (set(g[c]) - {p}))):
                    yield a, b, c, p


def path(g, u, v):
    return min(nx.all_shortest_paths(g, u, v))


def contact(data, labels, d, u, v, change):
    """Operate on singles. The altered law swaps instead of the quiet identity."""
    x, y = labels[u], labels[v]
    (term,) = data["exchange" if change else "repair"][x][y]
    labels[u], labels[v] = term["left"], term["right"]
    edge, sign = orient(u, v)
    d[edge] += sign * term["changeThirds"]


def route(data, labels, d, chain, change=True):
    before = labels.copy()
    shift = Q[before[chain[-1]]] - Q[before[chain[0]]] if change else 0
    target = d.copy()
    moves = list(pairwise(chain))
    for u, v in moves + moves[:-1][::-1]:
        contact(data, labels, d, u, v, change)
    if change:
        a, b = chain[0], chain[-1]
        before[a], before[b] = before[b], before[a]
    for u, v in moves:
        edge, s = orient(u, v)
        target[edge] += s * shift
    require(
        before == labels and target == d, "Returned intermediates and all facing writes"
    )


def writes(data, t, initial, chain, changed):
    a, b, c, p = t
    groups = [data["repair"][initial[x]][initial[y]] for x, y in [(a, b), (c, p)]]
    records = []
    for first, second in product(*groups):
        labels = initial.copy()
        d = Counter()
        for u, v, term in [(a, b, first), (c, p, second)]:
            labels[u], labels[v] = term["left"], term["right"]
            edge, s = orient(u, v)
            d[edge] += s * term["changeThirds"]
        route(data, labels, d, chain, changed)
        flag = tuple(x[k] for x in (first, second) for k in ("coin", "collar"))
        sign = first["amplitudeHalves"] * second["amplitudeHalves"]
        records.append((labels, d, flag, sign))
    require(len(records) == sum(z**2 for *_, z in records) == 16, "Repair alternatives")
    return records


def blind_port(data, t, chain, records):
    """Sum over all terminal records, retaining material, two collars and electric shifts."""
    a, b, c, p = t
    tree = nx.Graph([(a, b), (c, p), *pairwise(chain)])
    require(nx.is_tree(tree), "A common return tree")
    sums = [Counter() for _ in range(3)]
    for x, d, flags, sign in records:
        for u in (a, b, c):
            xp, dp = x.copy(), d.copy()
            route(data, xp, dp, path(tree, u, p))
            key = (
                tuple(sorted(xp.items())),
                tuple(sorted((e, v) for e, v in dp.items() if v)),
                flags,
            )
            sums[0][key] += sign
            sums[1][key] += sign * (-1 if x[p] == weak.UP else 1)
            sums[2][key, u] += sign
    readings = [F(weak.norm(s), 9 * len(records)) for s in sums]
    require(
        readings == [0, F(4, 9), F(1, 3)],
        "Blind, sign-reversed and path-copy probabilities",
    )
    return readings


def dress(g, q, m):
    """Common rational units for all facing cuts. Limit the tree current to the surveyed interior."""
    require(sum(q.values()) == 0, "Closed preparation")
    if m is None:
        tree = nx.bfs_tree(g.subgraph(q), min(q), sort_neighbors=sorted)
        residual, d = Counter(q), Counter()
        for u, v in reversed(list(nx.bfs_edges(tree, min(q)))):
            edge, s = orient(v, u)
            d[edge] = residual[v] * s
            residual[u] += residual[v]
        den = 1
    else:
        den = m.den
        potential = {i: sum(m.exact[i, j] * z for j, z in q.items()) for i in g}
        d = {(u, v): potential[u] - potential[v] for u, v in g.edges}
    facing = {}
    for u, v in g.edges:
        edge, s = orient(u, v)
        z = d[edge] * s
        facing[u, v], facing[v, u] = z, -z
    compare(facing)
    require(
        all(sum(facing[u, v] for v in g[u]) == den * q.get(u, 0) for u in g), "Balance"
    )
    return facing, den


def moment(charges, distance):
    """m = mean over every anchor a of sum_j q_j d(a,j)^2, with q in thirds."""
    return F(
        sum(q * distance[a][u] ** 2 for u, q in charges.items() for a in charges),
        3 * len(charges),
    )


def field(g, facing, den, labels, delta):
    f = facing.copy()
    for (u, v), z in delta.items():
        f[u, v] += z * den
        f[v, u] -= z * den
    compare(f)
    require(
        all(sum(f[u, v] for v in g[u]) == Q[labels.get(u, 0)] * den for u in g),
        "All single-site cuts",
    )
    return f


def inner_bound(variance):
    return F(1, 3) - 2 * (variance - F(1, 4))


def read(g, t, regions, records, facing, den, distance):
    a, b, c, p = t
    # Only the coin differs between the four copies of each assignment.
    grouped = Counter(
        (tuple(sorted(x.items())), tuple(sorted(d.items()))) for x, d, *_ in records
    )
    require(len(grouped) == 4 and set(grouped.values()) == {4}, "Coin independence")
    faces, readings, neutral = [], [], {}
    for ix, delta in sorted(grouped):
        x = dict(ix)
        f = field(g, facing, den, x, dict(delta))
        faces.append(f)
        q = [F(boundary(f, s), den) for s in regions]
        require(all(z in (-1, 2) for z in q), "Calibrated pair apertures")
        inner = F(boundary(f, regions[0] | regions[1]), den)
        require(
            inner == q[0] + q[1] and sum(q) == -Q[x[p]], "Nested charge sum and probe"
        )
        sites = {u: Q[z] for u, z in ix if u != p}
        readings.append(
            {
                "weak_labels_ABCP": [x[u] for u in t],
                "three_apertures_in_thirds": list(map(int, q)),
                "cut_AB_in_thirds": int(inner),
                "CP_in_thirds": F(f[c, p], den),
                "work": F(sum(f[e] ** 2 for e in g.edges), 18 * den**2),
            }
        )
        if x[p] == weak.UP:
            neutral[tuple(x[u] for u in t)] = (
                inner / 3,
                moment(dict(zip(t[:3], q, strict=True)), distance),
                moment(sites, distance),
            )
    # No sorting by probe or assignment enters V.
    v = F(
        sum(
            4 * sum(f[e] ** 2 for f in faces) - sum(f[e] for f in faces) ** 2
            for e in g.edges
        ),
        16 * 18 * den**2,
    )
    charges, coarse, full = [
        sum(vals) / 2 for vals in zip(*neutral.values(), strict=True)
    ]
    require(len(neutral) == 2 and charges >= inner_bound(v), "Fluctuation bound")
    for i, r in enumerate(readings):
        j = next(
            k
            for k, s in enumerate(readings)
            if all(
                u + w == 9
                for u, w in zip(
                    r["weak_labels_ABCP"], s["weak_labels_ABCP"], strict=True
                )
            )
        )
        if i > j:
            continue
        X = [F(faces[i][e] - faces[j][e], 3 * den) for e in g.edges]
        require(all(z.denominator == 1 for z in X), "Whole-charge route differences")
        far = r["weak_labels_ABCP"][2] == r["weak_labels_ABCP"][3]
        zones = [{a}, {c}]
        if far:
            zones = [
                {u for u in g if min(distance[a][u], distance[b][u]) <= radius}
                for radius in range(3)
            ]
        used = set()
        for region in zones:
            links = {(u, w) for u in region for w in g[u] if w not in region}
            edges = {orient(u, w)[0] for u, w in links}
            require(used.isdisjoint(edges), "Overlapping shell boundaries")
            used.update(edges)
            net = sum(faces[i][e] - faces[j][e] for e in links)
            require(abs(net) == (2 if far else 1) * 3 * den, "Cut difference")
        require(sum(z * z for z in X) >= (6 if far else 2), "Disjoint shell bound")
    return {
        "V": v,
        "neutral_inner_e": charges,
        "three_region_moment": coarse,
        "nine_site_moment": full,
        "outcomes": readings,
    }


def energy(outcomes):
    return sum(
        (1 if row["weak_labels_ABCP"][-1] == weak.UP else -1) * row["work"] / 2
        for row in outcomes
    )


def signs(z):
    return "positive" if z > 0 else "negative" if z < 0 else "zero"


def removal(g, data, records, t, regions, facing, den):
    """Move each occupied site into a separate outside vacancy, leaving the others intact."""
    spare = min(set(g) - set.union(*regions) - {t[-1]})
    rows = []
    for u in sorted([*set.union(*regions), t[-1]]):
        outcomes = Counter()
        for x, d, *_ in records:
            if x[t[-1]] != weak.UP:
                continue
            y, dy = {**dict.fromkeys(g, 0), **x}, d.copy()
            route(data, y, dy, path(g, u, spare))
            f = field(g, facing, den, y, dy)
            outcomes[
                (
                    int(F(boundary(f, regions[0] | regions[1]), den)),
                    int(F(boundary(f, regions[2]), den)),
                    y[spare],
                )
            ] += 1
        rows.append(
            {
                "removed": u,
                "counts_of_8_AB_C_store": [
                    [*k, n] for k, n in sorted(outcomes.items())
                ],
            }
        )
    return {"spare": spare, "neutral_probe_read_before_displacement": rows}


def loop_control(g, t, records, regions, facing, den):
    _, _, c, p = t
    h = g.copy()
    h.remove_edge(c, p)
    if not nx.has_path(h, p, c):
        return None
    circuit = [c, *path(h, p, c)]
    differences = {}
    for k in (-3, 0, 3):
        ref = facing.copy()
        for u, v in pairwise(circuit):
            ref[u, v] += k * den
            ref[v, u] -= k * den
        obs = read(
            g, t, regions, records, ref, den, dict(nx.all_pairs_shortest_path_length(g))
        )
        differences[k] = energy(obs["outcomes"])
        require(
            obs["V"] == F(1, 4) and obs["neutral_inner_e"] == F(1, 3), "Shifted charges"
        )
    require(
        differences[-3] == differences[0] + 1 and differences[3] == differences[0] - 1,
        "Cycle response",
    )
    return {"loop": circuit, "neutral_minus_charged": differences}


def panel(g, layouts, data, m):
    distance = dict(nx.all_pairs_shortest_path_length(g))
    control, raw, mass = Counter(), Counter(), Counter()
    logs, samples, swings = [], [], []
    first_cycle = None
    intensities = []
    variants = list(weak.words())
    require(
        len(variants) == 48 and all([Q[i] for i in w] == [1] * 6 for w in variants),
        "Colour degeneracy",
    )
    for t in layouts:
        a, b, c, p = t
        pairs = [sorted(set(g[x]) - {y}) for x, y in [(a, b), (b, a), (c, p)]]
        regions = [{x, *pair} for x, pair in zip(t[:3], pairs, strict=True)]
        core = set.union(*regions)
        require(len(core) == 9 and p not in core, "Distinct pairs")
        require(
            all(
                set(g[u]) & set(g[v]) == {s}
                for (u, v), s in zip(pairs, t[:3], strict=True)
            ),
            "Independently recovered centre",
        )
        require(
            min(distance[i][j] for i, j in product((a, b), (c, p))) >= 3, "Three shells"
        )
        tips = sum(pairs, [])
        chain = path(g.subgraph(core), b, c)
        differences = []
        for one, two in product((a, b), (c, p)):
            initial = {u: 6 if u in (one, two) else 0 for u in t}
            initial.update(dict(zip(tips, variants[0], strict=True)))
            facing, den = dress(g, {u: Q[z] for u, z in initial.items()}, m)
            results = []
            for changed in (False, True):
                records = writes(data, t, initial, chain, changed)
                profile = read(g, t, regions, records, facing, den, distance)
                results.append(profile)
                if one == a and two == c:
                    profile["blind_sign_copy"] = blind_port(data, t, chain, records)
                if not changed and first_cycle is None:
                    cycle = loop_control(g, t, records, regions, facing, den)
                    if cycle:
                        first_cycle = {"terminals": t, "doubles": [one, two], **cycle}
                if not logs and not changed:
                    omitted = removal(g, data, records, t, regions, facing, den)
            direct, other = results
            require(
                direct["V"] == F(1, 4)
                and direct["neutral_inner_e"] == F(1, 3)
                and direct["three_region_moment"] < 0
                and other["neutral_inner_e"] == F(-1, 6),
                "Opposite signs at fixed cut",
            )
            require(other["V"] >= F(1, 2), "Counterpreparation variance")
            gap = energy(direct["outcomes"])
            dif = sum(
                (1 if row["weak_labels_ABCP"][-1] == weak.UP else -1)
                * row["CP_in_thirds"] ** 2
                / 36
                for row in direct["outcomes"]
            )
            require(dif == gap, "Entire difference on probe link")
            differences.append(gap)
            raw[signs(direct["nine_site_moment"])] += 1
            control[other["V"]] += 1
            mass[signs(gap)] += 1
            intensities.append(gap)
            if not logs:
                samples.append(
                    {
                        "terminals": t,
                        "ordered_pairs": pairs,
                        "BC_route": chain,
                        "doubles": [one, two],
                        "direct": direct,
                        "changed": other,
                        "neutral_minus_charged": gap,
                        "removal": omitted,
                    }
                )
            logs.append(
                [
                    t,
                    one,
                    two,
                    *[
                        str(r[k])
                        for r in results
                        for k in (
                            "V",
                            "neutral_inner_e",
                            "three_region_moment",
                            "nine_site_moment",
                        )
                    ],
                    str(gap),
                ]
            )
        swings.append(min(differences) < 0 < max(differences))
    require(len(logs) > 0, "Need at least one complete aperture")
    return {
        "layouts": len(swings),
        "with_orientations": len(logs),
        "all_direct_V": "1/4",
        "all_direct_AB_e": "1/3",
        "all_changed_AB_e": "-1/6",
        "changed_V": {str(k): n for k, n in sorted(control.items())},
        "negative_three_region_moments": len(logs),
        "nine_site_moment_signs": dict(raw),
        "work_difference_signs": dict(mass),
        "gap_range": [min(intensities), max(intensities)],
        "orientation_reversals": sum(swings),
        "digest_of_all_layouts": sha256(json.dumps(logs).encode()).hexdigest(),
        "first": samples[0],
        "first_cycle": first_cycle,
    }


def graphs(archive):
    g = enrollment(archive)
    ap = Aperture(archive / "level202-r7904")
    h, exits = ap.graph(AB, 5)
    return {
        "level1": sorted(g.edges),
        "level202": sorted(h.edges),
        "exits202": sorted(exits.items()),
    }


def replay(archive=None, ldc=None):
    data = weak.columns(ldc)
    surveys = (
        graphs(archive)
        if archive
        else json.loads((HERE / "readings.json").read_text())["surveys"]
    )
    g, h = (nx.Graph(surveys[k]) for k in ("level1", "level202"))
    # The exact meter numbers its rows by increasing owner.
    l1 = nx.Graph()
    l1.add_nodes_from(range(80))
    l1.add_edges_from(g.edges)
    gates = dict(surveys["exits202"])
    far = [
        t
        for t in connected(h, AB)
        if not any(gates[u] for v in t[:3] for u in [v, *h[v]])
    ]
    require(len(far) > 0, "Unresolved five-link survey")
    results = {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "level202_manifest_sha256": closed_rims.MANIFEST,
        "design_sha256": DESIGN,
        "wasm_sha256": data["wasm_sha256"],
        "electric_reader_sha256": data["reader_sha256"],
        "surveys": surveys,
        "level1": panel(l1, connected(l1), data, Meter(l1)),
        "level202": panel(h, far, data, None),
    }
    return json.dumps(results, indent=2, default=str) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--ldc", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    if args.create and not args.archive:
        cli.error("--create requires the archive")
    payload = replay(args.archive, args.ldc)
    file = HERE / "readings.json"
    if args.create:
        with file.open("x") as out:
            out.write(payload)
    require(file.read_text() == payload, "Saved readings differ")
    for k in ("level1", "level202"):
        print(
            k,
            {
                a: b
                for a, b in json.loads(payload)[k].items()
                if a not in ("first", "first_cycle")
            },
        )
