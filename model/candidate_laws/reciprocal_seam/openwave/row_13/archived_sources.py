"""Reconstruct trimer candidates and compare their booked custody with their colour sectors."""

import argparse
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ..receipts import matches
from ..row_12.archived_gate_comparison import EXPECTED_MANIFEST, check, predict_charge
from .tagged_composites import PAIRS, WEAK_B, WEAK_C, chamber, singlet


HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1] / "runs/level202-r7904"
CAMERA = "fe407edbf44709b141e521ae054801e16de40c85615ca68747ab48364238f892"


@dataclass(frozen=True)
class Owner:
    key: int
    ring: int
    material: tuple
    incoming: int
    settled: int
    booked: int
    current: int | None
    peers: tuple
    services: tuple
    colour: int | None


def load_camera():
    raw = gzip.decompress((HERE / "trimer-camera.json.gz").read_bytes())
    check(sha256(raw).hexdigest() == CAMERA, "Different trimer camera")
    data = json.loads(raw)
    manifest = (RELEASE / "manifest.json").read_bytes()
    check(sha256(manifest).hexdigest() == data["manifest_sha256"] == EXPECTED_MANIFEST, "Different release")
    manifest = json.loads(manifest)
    summary = (RELEASE / "material/electric-summary.json").read_bytes()
    check(
        sha256(summary).hexdigest()
        == manifest["files"][data["run"] + "/material/electric-summary.json"]["sha256"],
        "Different electric preparation",
    )
    archive = json.loads(summary)
    check(
        tuple(archive["charge_thirds"]) == CHARGE_THIRDS
        and archive["electric_sha256"] == manifest["electric_sha256"],
        "Different charge calibration",
    )
    owners = {}
    for row, key, ring, n, end, kind, born, q, settled, slot, current, peers, words in data["rows"]:
        colour = None
        if n == 1:
            label = predict_charge(key, range(7), archive["seed"], archive["shot"])
            check(CHARGE_THIRDS[label] == q, "Seeded native stock disagrees with archived charge")
            check(
                (end, kind, born) == (1, 1, 255) and all(w >> 4 in (0, 3) for w in words) and q == settled,
                "Retained stock has a strict write or changed charge",
            )
            if q == 1:
                colour = label
        check(row not in owners and len(words) == len(peers) == 3, "Duplicate owner or missing port")
        check(
            slot == -128
            and current is None
            or slot in range(3)
            and isinstance(current, int)
            and words[slot] >> 4 != 3,
            "Unexpected archived booking",
        )
        owners[row] = Owner(
            key, ring, (n, end, kind, born), q, settled, slot, current, tuple(peers), tuple(words), colour
        )
    for row, owner in owners.items():
        for slot, peer in enumerate(owner.peers):
            if peer is None:
                check(owner.ring == data["radius"], "Clipped interior owner")
                continue
            other = owners[peer]
            back = other.peers.index(row)
            word = owner.services[slot]
            check(
                other.services[back] == (word & 240) + 4 * (word & 3) + ((word >> 2) & 3),
                "Inconsistent reciprocal primary service",
            )
            check((slot == owner.booked) == (back == other.booked), "Unpaired custody receipt")
            if slot == owner.booked:
                check(
                    owner.current == -other.current == other.settled - owner.settled,
                    "Inconsistent signed booked exchange",
                )
    return owners


def sector_instrument():
    """Signed and unsigned six-path filters assembled from native full exchanges."""
    words = list(product((1, 2, 3), repeat=3))
    swaps = []
    for i, j in ((0, 1), (1, 2)):
        matrix = np.zeros((27, 27), dtype=int)
        for col, word in enumerate(words):
            (primary,) = repair_terms(word[i], word[j])
            exchange = swap_term(primary.left, primary.right, primary.flux)
            check(
                (primary.left, primary.right, primary.amplitude, primary.collar)
                == (word[i], word[j], 1, None)
                and exchange.amplitude == 1
                and exchange.flux == 0,
                "Colour comparison wrote a branch or electric which-path mark",
            )
            after = list(word)
            after[i], after[j] = exchange.left, exchange.right
            matrix[words.index(tuple(after)), col] = 1
        swaps.append(matrix)
    a, b = swaps
    identity = np.eye(27, dtype=int)
    even = identity + a @ b + b @ a
    odd = a + b + a @ b @ a
    singlet, symmetric = even - odd, even + odd
    projectors = [singlet, 6 * identity - singlet - symmetric, symmetric]
    for i, p in enumerate(projectors):
        check(np.array_equal(p.T, p) and np.array_equal(p @ p, 6 * p), "Failed collective projection")
        for q in projectors[:i]:
            check(not np.any(p @ q), "Overlapping colour sectors")
        check(all(np.array_equal(s @ p @ s.T, p) for s in swaps), "Colour sectors change on custody transfer")
    ranks = [int(p.trace()) // 6 for p in projectors]
    check(ranks == [1, 16, 10], "Wrong trimer multiplicities")

    def weights(word):
        col = words.index(tuple(word))
        return tuple(Fraction(int(p[col, col]), 6) for p in projectors)

    # Compare probabilities for coherent filters with direct colour-word preparations.
    rgb = identity[:, words.index((1, 2, 3))]
    symmetric_rgb = symmetric @ rgb
    determinant = singlet @ rgb
    controls = {}
    for name, state in (
        ("ordered_RGB", rgb),
        ("three_red", identity[:, 0]),
        ("coherent_determinant", determinant),
        ("coherent_symmetric_RGB", symmetric_rgb),
    ):
        controls[name] = [str(Fraction(int(state @ p @ state), 6 * int(state @ state))) for p in projectors]
    return weights, {
        "order": ["singlet", "octets", "decuplet"],
        "projector_ranks": ranks,
        "independent_given_three_charge_heralds": [str(Fraction(r, 27)) for r in ranks],
        "three_charge_heralds": "27/125",
        "unconditional_singlet": "1/125",
        "controls": controls,
    }


def joint_readings(wedges, weights, instrument):
    """Measure custody and colour on commissioned replicas with a return to the same chart."""
    shots = 4096
    seed = 2026120413
    rng = np.random.Generator(np.random.PCG64(seed))
    # Each row of the integer table counts six equiprobable pointer slots.
    table = np.array([[int(6 * w) for w in weights(word)] for word in product((1, 2, 3), repeat=3)])
    output = {}
    for arm in ("seeded_basis", "unread_independent_references"):
        counts = defaultdict(Counter)
        for wedge in wedges:
            shape = wedge[-1]
            bins = counts[shape]
            bins["offered"] += shots
            labels = (
                np.tile(wedge[3:6], (shots, 1)) if arm == "seeded_basis" else rng.integers(1, 6, (shots, 3))
            )
            admitted = (labels <= 3).all(axis=1)
            bins["charge_rejected"] += int((~admitted).sum())
            n = int(admitted.sum())
            if shape == "unread_outside_camera":
                bins["receiver_unread"] += n
                continue
            # Sampling five-level basis labels implements the partial trace of
            # independent held references for this data-only joint observable.
            ids = (labels[admitted] - 1) @ np.array([9, 3, 1])
            cuts = table[ids].cumsum(axis=1)
            pointer = rng.integers(0, 6, n)
            sector = (pointer[:, None] >= cuts).sum(axis=1)
            for name, count in zip(instrument["order"], np.bincount(sector, minlength=3), strict=True):
                bins[name] += int(count)
        for bins in counts.values():
            check(
                bins["offered"] == sum(n for k, n in bins.items() if k != "offered"),
                "Unaccounted source or receiver refusal",
            )
        output[arm] = {s: dict(bins) for s, bins in sorted(counts.items())}
    return {"shots_per_wedge_per_arm": shots, "PCG64_seed": seed, "counts_by_custody": output}


def matching_layer(sites, neighbors):
    """All full-exchange matchings incident on the three tracked stocks, including idle."""
    for targets in product(*(sorted(neighbors[p] | {p}) for p in sites)):
        if len(set(targets)) != 3:
            continue
        if all(q not in sites or targets[sites.index(q)] == p for p, q in zip(sites, targets, strict=True)):
            yield targets


def release_controls(owners, wedges):
    neighbors = {
        p: {q for q, w in zip(r.peers, r.services, strict=True) if q is not None and w >> 4 != 3}
        for p, r in owners.items()
    }
    matchings = Counter()
    empty_outlets = 0
    for wedge in wedges:
        sites = tuple(wedge[:3])
        if any(owners[p].ring >= 24 for p in sites):
            continue
        empty_outlets += not any(neighbors[p] - set(sites) for p in sites)
        for targets in matching_layer(sites, neighbors):
            exits = set(targets) - set(sites)
            check(
                all(not (neighbors[p] & set(targets)) for p in exits),
                "A leaving stock retains a partner in one layer on this aperture",
            )
            matchings[len(exits)] += 1
    # Select the most central three-distinct word before opening the destination search.
    cases = [tuple(w[:3]) for w in wedges if len(set(w[3:6])) == 3]
    source = min(cases, key=lambda s: (max(owners[p].ring for p in s), s))
    frontier, seen = {source: []}, {tuple(sorted(source))}
    sizes = [1]
    while frontier:
        following = {}
        for sites, path in frontier.items():
            check(all(owners[p].ring < 24 for p in sites), "Exterior route could precede this control")
            for dest in matching_layer(sites, neighbors):
                group = tuple(sorted(dest))
                if group in seen:
                    continue
                seen.add(group)
                previous = [*path, sites]
                if (
                    set(dest).isdisjoint(source)
                    and sum(q in neighbors[p] for p, q in combinations(dest, 2)) >= 2
                ):
                    route = previous + [dest]
                    return {
                        "closed_collar_wedges": sum(all(owners[p].ring < 24 for p in w[:3]) for w in wedges),
                        "closed_collars_without_outlet": empty_outlets,
                        "matchings_by_stocks_leaving_support": {
                            str(k): v for k, v in sorted(matchings.items())
                        },
                        "first_disjoint_connected_route": [list(v) for v in route],
                        "connected_pairs_per_stage": [
                            sum(q in neighbors[p] for p, q in combinations(v, 2)) for v in route
                        ],
                        "complete_distinct_support_counts_before_first_destination": sizes,
                    }
                following[dest] = previous
        frontier = following
        sizes.append(len(following))
    raise ValueError("No accessible disjoint connected terminal")


def load_pockets(owners, home, routes, ports, weak_ports):
    """Follow original stocks and the change in each signed pointer during one loading arm."""
    # Local chamber port IDs are distinct from the archive's storage row IDs.
    pockets = list(range(12))
    check(set(owners).isdisjoint(pockets), "Archive and chamber register names overlap")
    named = {p: p for p in owners} | dict.fromkeys(pockets)
    labels = {None: 0}
    for p, r in owners.items():
        if r.material[1] == 1:
            labels[p] = r.colour or {0: 4, -3: 5}[r.settled]
        else:
            labels[p] = {0: 0, 2: 6}[r.material[1]]
        check(CHARGE_THIRDS[labels[p]] == r.settled, "Wrong archived input charge")
    flux = Counter()

    def exchange(a, b):
        edge = tuple(sorted((a, b)))
        orientation = 1 if a < b else -1
        left, right = labels[named[a]], labels[named[b]]
        term = swap_term(left, right, orientation * flux[edge])
        check((term.left, term.right, term.amplitude) == (right, left, 1), "Incomplete loading exchange")
        flux[edge] = orientation * term.flux
        named[a], named[b] = named[b], named[a]

    assigned = ports + weak_ports
    sources = []
    swaps = 0
    for route, pocket in zip(routes, assigned, strict=True):
        source = route[0]
        sources.append(source)
        there = list(zip(route, route[1:]))
        program = there + there[:-1][::-1]
        for a, b in program:
            exchange(a, b)
        exchange(home, pocket)
        for a, b in reversed(program):
            exchange(a, b)
        swaps += 2 * len(program)
    check(all(named[p] == (None if p in sources else p) for p in owners), "Displaced a source spectator")
    check([named[p] for p in assigned] == sources and all(named[p] is None for p in set(pockets) - set(assigned)),
          "Staging lost an original stock or filled an unused port")
    divergence = Counter()
    for (a, b), delta in flux.items():
        divergence[a] += delta
        divergence[b] -= delta
    for p, origin in named.items():
        before = owners[p].settled if p in owners else 0
        check(divergence[p] == CHARGE_THIRDS[labels[origin]] - before, "Loading current violates local Gauss balance")
    weak = sum(labels[named[p]] == 5 for p in pockets)
    total = sum(divergence[p] for p in pockets)
    check(weak == len(weak_ports) and total == 6 - 3 * weak, "Wrong weak load or chamber charge")
    return {"inter_owner_swaps": swaps, "loading_port_swaps": len(assigned),
            "weak_stocks": weak, "chamber_charge_thirds": total}


def chamber_sources(owners):
    """Commission a transfer from six separately recorded stocks into the tagged collider preparation."""
    cells, _, _ = chamber()
    home = cells[1]
    parent, hops = {home: None}, {home: 0}
    queue = deque([home])
    while queue:
        p = queue.popleft()
        for q, w in sorted(zip(owners[p].peers, owners[p].services, strict=True), key=lambda x: x[0] or -1):
            if q is not None and w >> 4 != 3 and q not in parent:
                parent[q], hops[q] = p, hops[p] + 1
                queue.append(q)
    held = [p for p in sorted(hops, key=lambda p: (hops[p], p)) if owners[p].material == (1, 1, 1, 255)]
    coloured = [p for p in held if owners[p].settled == 1]
    lower = [p for p in held if owners[p].settled == -3]
    ports = [v for pair in PAIRS for v in pair]
    state = singlet(PAIRS)
    dimension = 3**6
    norm = sum(v * v for v in state.values())
    check(norm == 48 and len(state) == 48, "Unexpected input rank-one projector")
    # This basis column check ranges over all input words, independently of the archive cohort.
    accepted = set()
    for word in product((1, 2, 3), repeat=6):
        basis = [0] * len(next(iter(state)))
        for p, v in zip(ports, word, strict=True):
            basis[p] = v
        amplitude = state.get(tuple(basis), 0)
        pairs = [set(word[i : i + 2]) for i in (0, 2, 4)]
        distinct_tags = len({frozenset(pair) for pair in pairs}) == 3 and all(
            len(pair) == 2 for pair in pairs
        )
        check(bool(amplitude) == distinct_tags, "Pair antisymmetry and singlet detector disagree")
        if amplitude:
            accepted.add(word)
    groups = min(len(coloured) // 6, len(lower) // 2)
    rng = np.random.Generator(np.random.PCG64(2026120414))
    copies = 4096
    records = []
    for i in range(groups):
        sources = coloured[6 * i : 6 * i + 6] + lower[2 * i : 2 * i + 2]
        labels = tuple(owners[p].colour for p in sources[:6])
        success = Fraction(int(labels in accepted), norm)
        # A return over the same contacts restores each intermediary owner after
        # exchanging the source stock with the vacant receiving register.
        routes = []
        for p in sources:
            route = [p]
            while route[-1] != home:
                route.append(parent[route[-1]])
            routes.append(route)
        counts = {}
        loading = {}
        for arm, weak_ports in (("uud", [WEAK_C]), ("udd", [WEAK_C, WEAK_B])):
            loading[arm] = load_pockets(owners, home, routes[:6 + len(weak_ports)], ports, weak_ports)
            clicks = int(rng.binomial(copies, float(success)))
            counts[arm] = {"accepted": clicks, "rejected": copies - clicks}
        records.append(
            {
                "group": i,
                "colour_rows": sources[:6],
                "lower_weak_rows": sources[6:],
                "route_hops": [len(route) - 1 for route in routes],
                "loading": loading,
                "basis": list(labels),
                "projector_probability": str(success),
                "commissioned_clicks": counts,
            }
        )
    first = next(r for r in records if r["projector_probability"] != "0")
    explicit = []
    for source in first["colour_rows"] + first["lower_weak_rows"]:
        route = [source]
        while route[-1] != home:
            route.append(parent[route[-1]])
        explicit.append(route)
    return {
        "home": home,
        "colour_ports": ports,
        "lower_weak_ports": {"uud": [WEAK_C], "udd": [WEAK_C, WEAK_B]},
        "reachable_retained_charges": {
            "one_third": len(coloured),
            "lower_weak": len(lower),
            "neutral": len(held) - len(coloured) - len(lower),
        },
        "leftover_after_grouping": {
            "one_third": len(coloured) - 6 * groups,
            "lower_weak": len(lower) - 2 * groups,
        },
        "word_columns": dimension,
        "nonzero_columns": len(accepted),
        "projector_norm_squared": norm,
        "success_given_six_colour_and_weak_heralds": str(Fraction(1, dimension)),
        "success_including_all_five_level_heralds": {"uud": "1/78125", "udd": "1/390625"},
        "successful_basis_groups": sum(r["projector_probability"] != "0" for r in records),
        "replicas_per_group_per_arm": copies,
        "PCG64_seed": 2026120414,
        "first_nonzero_group": first["group"],
        "first_nonzero_routes_to_home": explicit,
        "groups": records,
    }


def report():
    owners = load_camera()
    weights, instrument = sector_instrument()
    roots = (repair_terms(0, 6), repair_terms(6, 0))
    weak_outputs = sorted({(term.left, term.right) for branch in roots for term in branch})
    check(weak_outputs == [(4, 5), (5, 4)], "Strict write produces a coloured constituent")
    retained = {a for a, r in owners.items() if r.material == (1, 1, 1, 255)}
    status = Counter()
    source_words = Counter()
    shapes = defaultdict(list)
    wedges = []
    for center, own in owners.items():
        for i, j in combinations(range(3), 2):
            a, b = own.peers[i], own.peers[j]
            if a is None or b is None:
                status["one_or_more_outer_ports"] += 1
                continue
            if own.services[i] >> 4 == 3 or own.services[j] >> 4 == 3:
                status["one_or_more_refused_seams"] += 1
                continue
            path = (min(a, b), center, max(a, b))
            if not all(p in retained for p in path):
                status["one_or_more_not_retained_single"] += 1
                continue
            colours = tuple(owners[p].colour for p in path)
            if None in colours:
                status["one_or_more_failed_charge_heralds"] += 1
                continue
            status["three_retained_colours"] += 1
            source_words[colours] += 1
            positions = [p if owners[p].booked < 0 else owners[p].peers[owners[p].booked] for p in path]
            if None in positions:
                shape = "unread_outside_camera"
            else:
                check(len(set(positions)) == 3, "Full exchanges merged two original stocks")
                for src, dst in zip(path, positions, strict=True):
                    if src != dst:
                        check(owners[dst].peers[owners[dst].booked] == src, "Inverse lost stock custody")
                links = sum(
                    q in owners[p].peers and owners[p].services[owners[p].peers.index(q)] >> 4 != 3
                    for p, q in combinations(positions, 2)
                )
                shape = ("three_singletons", "pair_and_single", "connected", "connected")[links]
            sector = weights(colours)
            shapes[shape].append(sector)
            wedges.append([*path, *colours, *positions, shape])
    by_shape = {
        s: {
            "wedges": len(records),
            "seeded_sector_means": [str(sum(col) / len(records)) for col in zip(*records, strict=True)],
        }
        for s, records in sorted(shapes.items())
    }
    for s, row in by_shape.items():
        panel = [w for w in wedges if w[-1] == s]
        row["original_owners_retained"] = {
            str(k): n for k, n in sorted(Counter(len(set(w[:3]) & set(w[6:9])) for w in panel).items())
        }
        row["individual_stocks_booked"] = {
            str(k): n
            for k, n in sorted(
                Counter(sum(a != b for a, b in zip(w[:3], w[6:9], strict=True)) for w in panel).items()
            )
        }
    sizes = Counter(len(set(word)) for word in source_words.elements())
    sum_weights = [sum(n * weights(word)[i] for word, n in source_words.items()) for i in range(3)]
    return {
        "manifest_sha256": EXPECTED_MANIFEST,
        "uncompressed_camera_sha256": CAMERA,
        "owners": len(owners),
        "retained": len(retained),
        "retained_colour": sum(r.colour is not None for r in owners.values()),
        "wedge_selection": dict(status),
        "wholly_inside_ring_24": sum(max(owners[a].ring for a in w[:3]) < 24 for w in wedges),
        "strict_write_owned_ends": sum(r.material[2] == 2 for r in owners.values()),
        "strict_write_allowed_words": weak_outputs,
        "sector_instrument": instrument,
        "basis_words_in_path_order": {"".join(map(str, word)): n for word, n in sorted(source_words.items())},
        "basis_distinct_labels": {str(k): v for k, v in sorted(sizes.items())},
        "seeded_sector_means": [str(s / len(wedges)) for s in sum_weights],
        "after_booked_exchanges": by_shape,
        "matching_controls": release_controls(owners, wedges),
        "six_colour_chamber_sources": chamber_sources(owners),
        "commissioned_joint_readings": joint_readings(wedges, weights, instrument),
        "wedge_record_fields": [
            "left",
            "center",
            "right",
            "left_label",
            "center_label",
            "right_label",
            "left_recipient",
            "center_recipient",
            "right_recipient",
            "custody_shape",
        ],
        "wedges": wedges,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        check(matches(HERE / "archived-sources.json", result), "Different archived trimer source census")
        print(f"Verified the colour preparations and booked positions of {len(result['wedges'])} candidates.")
    else:
        print(json.dumps(result, indent=2))
