"""Finite readings of two tagged composites and a fixed-inventory colour probe."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import networkx as nx
from ....electric import CHARGE_THIRDS, swap_term
from ...experiments.held_reference_class import sphere_arms as archive_reader
from ...row_13 import tagged_composites as tags

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parents[1] / "row_13/transfer-barrier.json"
EXPECTED = {
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
}
COLOURS = {x for pair in tags.PAIRS for x in pair}
WEAK = {tags.WEAK_B, tags.WEAK_C}


def charge_profiles():
    owners, edges, _ = tags.chamber()
    graph = nx.Graph(edges)
    cell = nx.Graph(tags.CELL_SEAMS)
    dist = dict(nx.all_pairs_shortest_path_length(cell))
    q = [0] * 36
    for p in COLOURS | WEAK:
        q[12 + p] = 1 if p in COLOURS else -3
    # Balance the neutral opening on a spanning tree. Subsequent currents come from
    # native swaps. Changing the tree adds a divergence-free field to every cut.
    field = Counter()
    subtree = list(q)

    def add_current(a, b, j):
        field[tuple(sorted((a, b)))] += j if a < b else -j

    for a, b in reversed(list(nx.bfs_edges(graph, 12))):
        add_current(b, a, subtree[b])
        subtree[a] += subtree[b]

    def cut(ports):
        return sum(j * ((a in ports) - (b in ports)) for (a, b), j in field.items())

    def read(base):
        means = defaultdict(F)
        words = tags.source_words(edges, sorted(WEAK), False, base)
        norm = sum(a * a for a in words.values())
        for a, b in edges:
            overlap = 0
            for w, amplitude in words.items():
                t = swap_term(w[a], w[b])
                swapped = list(w)
                swapped[a], swapped[b] = t.left, t.right
                if t.flux == 0:
                    overlap += (
                        amplitude * words.get(tuple(swapped), 0) * int(t.amplitude)
                    )
            w = next(iter(words))
            h = 8 * ((w[a] != 0) != (w[b] != 0)) + F(norm - overlap, 2 * norm)
            means[a] += h / 2
            means[b] += h / 2
        result = {}
        for label, weight in (
            ("load", {p: 1 for p in COLOURS | WEAK}),
            ("contact", {p: means[base + p] for p in cell}),
        ):
            costs = {
                i: sum(w * dist[i][p] ** 2 for p, w in weight.items()) for i in cell
            }
            centers = sorted(i for i in cell if costs[i] == min(costs.values()))
            profiles = [
                [cut({base + p for p in cell if dist[i][p] == r}) for r in range(4)]
                for i in centers
            ]
            shell = [F(sum(vals), len(centers)) for vals in zip(*profiles)]
            moment = sum(v * r * r for r, v in enumerate(shell)) / 3
            result[label] = {
                "centres": centers,
                "shell_thirds_by_centre": profiles,
                "mean_shell_thirds": list(map(str, shell)),
                "mean_square_e_gateway_squared": str(moment),
            }
        return result

    start = read(12)
    assert all(cut({i}) == q[i] for i in graph)
    transfer = json.loads(TRANSFER.read_text())["complete_native_transfers"]["udd"]
    stocks = [0] * 36
    for p in COLOURS | WEAK:
        stocks[12 + p] = 1 if p in COLOURS else 5
    route = transfer["tag_setup"] + transfer["delivery"] + transfer["tag_sort"]
    for a, b in route:
        t = swap_term(stocks[a], stocks[b])
        add_current(a, b, t.flux)
        stocks[a], stocks[b] = t.left, t.right
    assert all(cut({i}) == CHARGE_THIRDS[stocks[i]] for i in graph)
    assert [cut({24 + p}) for p in range(12)] == q[12:24]
    finish = read(24)
    # Charge scrambles preserve the measured load centre and total neutral stock.
    controls = Counter()
    for weak in combinations(sorted(COLOURS | WEAK), 2):
        signal = sum(
            sum((-3 if p in weak else 1) * dist[i][p] ** 2 for p in COLOURS | WEAK)
            for i in start["load"]["centres"]
        )
        controls[
            "positive" if signal > 0 else "negative" if signal < 0 else "zero"
        ] += 1
    for station in (start, finish):
        assert station["load"]["mean_shell_thirds"] == ["1", "-1", "0", "0"]
        assert station["contact"]["mean_shell_thirds"] == ["0", "2", "-3", "1"]
        assert all(
            arm["mean_square_e_gateway_squared"] == "-1/3" for arm in station.values()
        )
    return {
        "owners": owners,
        "source": start,
        "receiver": finish,
        "bookings": len(route),
        "all_28_charge_assignments_at_fixed_load": dict(controls),
    }


def pair_work():
    def mouth(neutral, red=False):
        # Uniform independent cell orientations. Each named port visits one mouth equally often.
        return [
            4 if neutral else 5,
            6 if red else 2,
            0 if red else 2,
            0 if red else 2,
            0,
            2 if neutral else 1,
        ]

    def energy(a, b):
        term = swap_term(a, b)
        overlap = (
            int(term.amplitude)
            if (a, b, 0) == (term.left, term.right, term.flux)
            else 0
        )
        return 8 * ((a != 0) != (b != 0)) + F(1 - overlap, 2)

    def saved(left, right):
        return (
            sum(
                x * y * (energy(a, 0) + energy(0, b) - energy(a, b))
                for a, x in enumerate(left)
                for b, y in enumerate(right)
            )
            / 144
        )

    p, n = mouth(False), mouth(True)
    pp, pn, nn = saved(p, p), saved(p, n), saved(n, n)
    assert 2 * pn - pp - nn == -F(17, 144)
    return {
        "pp": str(pp),
        "pn": str(pn),
        "nn": str(nn),
        "2pn_minus_pp_minus_nn": str(2 * pn - pp - nn),
        "same_inventory_all_red_pn": str(saved(mouth(False, True), mouth(True, True))),
    }


def sectors(word):
    # Expectations of the S3 antisymmetrizer and symmetrizer on a sharp word.
    p1, p10 = F(0), F(0)
    for perm in permutations(range(3)):
        if tuple(word[i] for i in perm) != word:
            continue
        p10 += F(1, 6)
        inversions = sum(a > b for a, b in combinations(perm, 2))
        p1 += F((-1) ** inversions, 6)
    return p1, 1 - p1 - p10, p10


def level_two(archive):
    arr, _ = archive_reader.cut_census.load_level(archive, 2)
    sphere = archive_reader.Sphere(arr)
    electric = arr["electric"]
    assert (sphere.cohort(0) == electric).all()
    _, stocks = sphere.labels(0, electric)
    return sphere, stocks


def scale_readings(archive):
    sphere, stocks = level_two(archive)
    graph = nx.Graph()
    graph.add_nodes_from(range(sphere.n))
    graph.add_edges_from(sphere.edges)
    result = {}
    arms = defaultdict(dict)
    for size in (7, 12, 19):
        totals = [F(0)] * 3
        for home in graph:
            d = nx.single_source_shortest_path_length(graph, home)
            if len(d) < size:
                continue
            collar = sorted(d, key=lambda p: (d[p], p))[:size]
            marks = tuple(sorted(p for p in collar if stocks[p] in (1, 2, 3)))
            if len(marks) != 3:
                continue
            arms[size][home] = marks
            totals = [
                a + b for a, b in zip(totals, sectors(tuple(stocks[i] for i in marks)))
            ]
        count = len(arms[size])
        if not count:
            result[str(size)] = {"admitted": 0}
            continue
        p1, p8, p10 = [t / count for t in totals]
        gap_product_difference = p1 * p10 / 10 - (p8 / 16) ** 2
        result[str(size)] = {
            "admitted": count,
            "p1_p8_p10": list(map(str, (p1, p8, p10))),
            "pooled_octet_residual": str(gap_product_difference),
            "single_octet_dimension_residual": str(p1 * p10 / 10 - (p8 / 8) ** 2),
        }
    result["same_three_at_7_and_12"] = sum(
        arms[12].get(h) == t for h, t in arms[7].items()
    )
    result["same_three_at_12_and_19"] = sum(
        arms[19].get(h) == t for h, t in arms[12].items()
    )
    result["same_three_at_7_and_19"] = sum(
        arms[19].get(h) == t for h, t in arms[7].items()
    )
    # Positive sensitivity control: multiply each multiplicity by r^(C2/3).
    r = F(1, 2)
    z = 1 + 16 * r + 10 * r * r
    p1, p8, p10 = 1 / z, 16 * r / z, 10 * r * r / z
    assert p1 * p10 / 10 == (p8 / 16) ** 2 and p8 / (16 * p1) == r
    result["planted_ratio_and_probabilities"] = list(map(str, (r, p1, p8, p10)))
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("observations", type=Path)
    p.add_argument("--verify", action="store_true")
    p.add_argument(
        "--player-inputs",
        action="store_true",
        help="Export the archived inputs used by the browser implementation",
    )
    args = p.parse_args()
    for name, digest in EXPECTED.items():
        assert (
            sha256(
                (args.observations / name / "manifest.json").read_bytes()
            ).hexdigest()
            == digest
        )
    if args.player_inputs:
        sphere, stocks = level_two(args.observations)
        owners, edges, _ = tags.chamber()
        transfer = json.loads(TRANSFER.read_text())["complete_native_transfers"]["udd"]
        inputs = {
            "release": "20261203-electric-seams-v1",
            "manifests": EXPECTED,
            "owners": owners,
            "cellEdges": tags.CELL_SEAMS,
            "gateways": edges[-2:],
            "pairs": tags.PAIRS,
            "weak": [tags.WEAK_C, tags.WEAK_B],
            "route": transfer["tag_setup"]
            + transfer["delivery"]
            + transfer["tag_sort"],
            "sphereEdges": sphere.edges,
            "settledStocks": stocks,
        }
        print(
            "// Archive inputs from tagged_profiles/check.py --player-inputs. Each stage computes its own readings."
        )
        print(
            "export default "
            + json.dumps(inputs, default=int, separators=(",", ":"))
            + ";"
        )
        return
    report = {
        "release": "20261203-electric-seams-v1",
        "manifests": EXPECTED,
        "profile": charge_profiles(),
        "contact_saving_exchange_units": pair_work(),
        "colour_collars": scale_readings(args.observations),
    }
    data = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.verify:
        if (HERE / "result.json").read_text() != data:
            raise ValueError("Changed observer readings")
        print(
            "Verified both profile stations, the mixed-pair controls and all three collar sizes."
        )
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
