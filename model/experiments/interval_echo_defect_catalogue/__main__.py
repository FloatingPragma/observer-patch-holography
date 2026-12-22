"""Enumerate the local load records and compare the measured particle candidates."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.candidate_laws.contrast_memory_spherical_v1.sectors import BinarySector
from model.candidate_laws.interval_echo.openwave.row_04_compact import gateway_bound
from model.executable_model import cell, rotations
from model.experiments.interval_echo_gauge.flag_measure.measure import meter


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
POWERS = 3 ** np.arange(12, dtype=np.int64)
COLUMNS = [
    "ports_0_to_11",
    "orientations",
    "squared_mismatch",
    "unequal_seams",
    "shape_changing_swaps",
]


def rotation_count(rotation):
    unseen = set(range(len(rotation)))
    cycles = 0
    while unseen:
        j = next(iter(unseen))
        while j in unseen:
            unseen.remove(j)
            j = rotation[j]
        cycles += 1
    return cycles


def formation_energy(row):
    """Mean energy in the empty-cell reference at the native mismatch cost."""
    return 8 * row[2] + Fraction(row[3], 2)


def local_shapes():
    turns = np.array(rotations(), dtype=int)
    tags = np.array(meter())
    np.testing.assert_array_equal(tags, [0, 1, 2])
    weights = POWERS[turns]
    total = 3 ** len(POWERS)
    canonical = np.full(total, -1, dtype=int)
    orbit_sizes = {}
    for code in range(total):
        if canonical[code] >= 0:
            continue
        word = tags[(code // POWERS) % 3]
        images = np.unique(weights @ word)
        assert images[0] == code and np.all(canonical[images] == -1)
        canonical[images] = code
        orbit_sizes[code] = len(images)

    edge_a, edge_b = np.array(cell().seams).T
    rows, sectors, protected = [], Counter(), []
    for code, size in orbit_sizes.items():
        word = (code // POWERS) % 3
        difference = word[edge_b] - word[edge_a]
        unlike = int(np.count_nonzero(difference))
        mismatch = int(word @ word + difference @ difference)
        swapped = code + difference * (POWERS[edge_a] - POWERS[edge_b])
        escapes = int(np.count_nonzero(canonical[swapped] != code))
        label = "".join(map(str, word))
        histogram = tuple(int(x) for x in np.bincount(word, minlength=3))
        sectors[histogram] += 1
        if not escapes:
            protected.append((label, histogram))
        rows.append([label, size, mismatch, unlike, escapes])

    cycle_counts = Counter(rotation_count(t) for t in turns)
    burnside_sum = sum(3**cycles * count for cycles, count in cycle_counts.items())
    assert sum(orbit_sizes.values()) == total
    assert burnside_sum == len(rows) * len(turns)
    assert {label for label, hist in protected} == {
        row[0]
        for row in rows
        if sectors[tuple(row[0].count(str(x)) for x in range(3))] == 1
    }
    counts_by_energy = Counter(formation_energy(row) for row in rows)
    audit = dict(
        words=total,
        rotations=len(turns),
        orbits=len(rows),
        histograms=len(sectors),
        distinct_mean_formation_energies=len(counts_by_energy),
        energies_identifying_a_single_shape=sum(
            n == 1 for n in counts_by_energy.values()
        ),
        most_shapes_at_one_mean_energy=max(counts_by_energy.values()),
        rotations_by_number_of_cycles=dict(sorted(cycle_counts.items())),
        invariant_shape_words=[label for label, _ in protected],
        stationary_sharp_words=[row[0] for row in rows if row[3] == 0],
    )
    return audit, rows


def confined_spectrum():
    adjacency = sp.Matrix(cell().adjacency().toarray().astype(int).tolist())
    turns = rotations()
    boards = {}
    # Charts related by a rotation have the same invariant subspace in
    # rotated coordinates. Count every actual cell before reducing its chart.
    for size, charts in gateway_bound.board_charts().items():
        classes = Counter()
        for tips, count in charts.items():
            representative = min(tuple(sorted(turn[i] for i in tips)) for turn in turns)
            classes[representative] += count
        rows = []
        for tips, count in sorted(classes.items()):
            projector = gateway_bound.dark_projector(tips)
            basis = sp.Matrix.hstack(*projector.columnspace())
            pivots = list(basis.T.rref()[1])
            local = basis[pivots, :].inv() * (adjacency * basis)[pivots, :]
            assert adjacency * basis == basis * local
            # One load on the empty host. The outward amplitudes vanish and
            # the internal degree is five on the support of the projector.
            energies = (
                48 * sp.eye(local.rows) + (5 * sp.eye(local.rows) - local) / 2
            ).eigenvals()
            rows.append(
                dict(
                    gateways=list(tips),
                    cells=count,
                    dimension=local.rows,
                    energy_multiplicities={
                        str(e): int(m)
                        for e, m in sorted(energies.items(), key=lambda t: float(t[0]))
                    },
                )
            )
        assert sum(r["cells"] for r in rows) == size
        boards[str(size)] = dict(
            cell_charts=rows,
            total_confined_dimension=sum(r["cells"] * r["dimension"] for r in rows),
        )
    return boards


def equal_cost_position_test(shapes):
    """Two equal-energy preparations with different observable separations."""
    board = cell()
    sector = BinarySector(board, 2)
    h = sector.hamiltonian(8, shifted=False)
    levels, basis = np.linalg.eigh(h)
    distance = shortest_path(board.adjacency(), directed=False, unweighted=True).astype(
        int
    )
    pairs = np.array(sector.states)
    turns = rotations()
    charts = [tuple(range(board.n)), next(t for t in turns if t[0] != 0)]
    shots = 65536
    rows = []
    for word, _, cost, unequal, exits in shapes:
        if word.count("1") != 2 or "2" in word or cost != 12:
            continue
        a, b = (i for i, v in enumerate(word) if v == "1")
        source = sector.index[(a, b)]
        assert h[source, source] == 8 * cost + unequal / 2 == 101
        outside = distance[pairs[:, 0], pairs[:, 1]] != distance[a, b]
        assert 4 * (h[outside, source] @ h[outside, source]) == exits
        banks = []
        for appointment, time in enumerate((0, 0.125, 0.5)):
            evolved = basis @ (np.exp(-1j * time * levels) * basis[source, :])
            probability = np.round(abs(evolved) ** 2, 14)
            probability /= probability.sum()
            for reader, chart in enumerate(charts):
                translated = np.array(chart)[pairs]
                bins = distance[translated[:, 0], translated[:, 1]]
                np.testing.assert_array_equal(bins, distance[pairs[:, 0], pairs[:, 1]])
                # Independent preparations in each chart, with every count
                # recorded in the local receiver's own 66 pair addresses.
                permutation = [sector.index[tuple(sorted(pair))] for pair in translated]
                local = np.empty_like(probability)
                local[permutation] = probability
                seed = 82100 + 100 * distance[a, b] + 10 * appointment + reader
                counts = np.random.default_rng(seed).multinomial(shots, local)
                by_distance = [
                    int(counts[distance[tuple(pairs.T)] == j].sum()) for j in (1, 2, 3)
                ]
                if time == 0:
                    assert by_distance[distance[a, b] - 1] == shots
                banks.append(
                    dict(
                        chart=reader,
                        time=time,
                        seed=int(seed),
                        pair_counts=counts.tolist(),
                        distances_1_2_3=by_distance,
                    )
                )
        rows.append(
            dict(
                source_word=word,
                separation=int(distance[a, b]),
                sharp_mean_energy=101,
                squared_mismatch=cost,
                unlike_seams=unequal,
                shape_escape_coefficient=exits / 4,
                observations=banks,
            )
        )
    assert sorted(r["separation"] for r in rows) == [2, 3]
    return dict(
        shots_per_bank=shots,
        charts=charts,
        pair_address_order=pairs.tolist(),
        sources=rows,
    )


def measured_candidates():
    inputs = {}

    def read(path):
        data = (ROOT / path).read_bytes()
        inputs[path] = sha256(data).hexdigest()
        return json.loads(data)

    publications = "model/candidate_laws/interval_echo/openwave/"
    directory = "model/experiments/interval_echo_lepton_register/pole_meter/"
    family = read(
        publications + "electron_field/lepton_family/arrival_spin/anchor_spectrum.json"
    )
    bound = read(publications + "row_11_spectrum/mobile_bound/results.json")
    guide = read(directory + "guide_energy.json")
    exchange = read(
        "model/experiments/interval_echo_defect_catalogue/guide_exchange/results.json"
    )
    motion = read(
        "model/experiments/interval_echo_defect_catalogue/motion/records.json"
    )
    velocity = {}
    for direction in (-1, 0, 1):
        banks = [
            bank
            for case in motion["cases"]
            if case["direction"] == direction
            for bank in case["held"]
        ]
        speeds = [
            bank[field]
            for bank in banks
            for field in ("mean_velocity", "second_chart_velocity")
        ]
        bounds = [pair for bank in banks for pair in bank["velocity_intervals"]]
        velocity[str(direction)] = dict(
            point_range=[min(speeds), max(speeds)],
            simultaneous_99_envelope=[
                min(x[0] for x in bounds),
                max(x[1] for x in bounds),
            ],
        )
    compact = read(directory + "repair_energy.json")["panels"]["native_20"]
    centre = read("code/defect_particle_classes/results.json")
    particles = []
    for row in bound["cases"]:
        if row["kappa"] != 8:
            continue
        metrology = sorted(row["momentum_metrology"], key=lambda entry: entry["mode"])
        rest = metrology[0]["fit"]["energy"]
        first = metrology[1]["fit"]["energy"] - rest
        assert abs(first - row["measured_gaps"][0]) < 1e-11
        target = {1: 4, 3: 4096, 5: 33554432}[row["defects"]]
        flight = next(
            t for t in row["localized_flight"]["records"] if t["time"] == target
        )
        particles.append(
            dict(
                defects=row["defects"],
                signed_load=-1,
                rest=rest,
                rest_radius_99=metrology[0]["fit"]["radius_99"],
                first_recoil=first,
                flight_time=target,
                intact_at_other_owners=flight["all_outside_initial_owners"],
                enrolled=bound["shots_per_setting"],
            )
        )
    particles.sort(key=lambda row: row["defects"])
    assert [row["defects"] for row in particles] == [1, 3, 5]
    e1, e2, e3 = [r["rest"] for r in particles]
    electron, muon, tau = family["comparison"]["measured"]
    vac = next(
        r
        for r in compact["readings"]
        if r["storage_degree"] == 6 and r["stock"] == "vacancy"
    )
    return dict(
        source_sha256=inputs,
        compact_filled_host_vacancy=vac,
        guide_storage_prediction=guide["predicted_rest"],
        guide_velocity_by_source=velocity,
        two_identical_guide_exceptions=exchange["exchange_phase_quadratures"],
        guide_rest_reads=[
            dict(
                owner=r["owner"],
                sign=r["sign"],
                frequency=r["modes"][0]["frequency"],
                fit_se=r["modes"][0]["fit_se"],
            )
            for r in guide["readers"]
        ],
        moving_patterns=particles,
        heavy_minus_light_over_middle_minus_light=dict(
            material=(e3 - e1) / (e2 - e1),
            measured_leptons=(tau - electron) / (muon - electron),
        ),
        compiled_field_ratios=family["scale_audit"]["closed_form_ratios"],
        physical_field_comparison_MeV=family["comparison"]["measured"],
        five_level_code_centre_classes=centre["class_table"],
    )


def build():
    assert all(law.exact_checks()["checks"].values())
    audit, shapes = local_shapes()
    return dict(
        sharp_cell=audit,
        equal_cost_position_test=equal_cost_position_test(shapes),
        confined_one_load=confined_spectrum(),
        candidate_comparisons=measured_candidates(),
        shape_columns=COLUMNS,
        shapes=shapes,
    )


def serialized(data):
    # Keep each record on one line for a readable, searchable full catalogue.
    head = {k: v for k, v in data.items() if k != "shapes"}
    rows = ",\n".join("    " + json.dumps(row) for row in data["shapes"])
    return json.dumps(head, indent=2)[:-2] + ',\n  "shapes": [\n' + rows + "\n  ]\n}\n"


def species_lookup(name, path):
    ledger = json.loads((ROOT / "docs/registers/OBSERVABLES.json").read_bytes())
    species = [r for r in ledger["rows"] if r.get("category") == "Particle Catalogue"]
    if name is None:
        return [
            {"id": r["id"], "name": r["name"], "identification": r["status"]}
            for r in species
        ]
    query = name.casefold().strip()
    shortlist = json.loads(
        (HERE / "particle_search/elementary_candidates.json").read_bytes()
    )
    catalogue_ids = {
        "gamma": "photon",
        "g": "gluon",
        "W": "wplus",
        "Z": "z",
        "H": "higgs",
    }
    by_register_id = {
        "pc-" + catalogue_ids.get(entry["id"], entry["id"]): entry
        for entry in shortlist["candidates"]
    }
    channel = next(
        (item for item in shortlist["charge_channels"]
         if query in {item["label"].casefold(), *item["aliases"]}),
        None,
    )
    gluon_component = shortlist["gluon_basis"].get(query)
    if channel:
        query = channel["family"].casefold()
    elif gluon_component:
        query = "g"
    for register_id, entry in by_register_id.items():
        if query in {entry["id"].casefold(), entry["particle"].casefold()}:
            query = register_id
            break
    matches = [
        r
        for r in species
        if query
        in {
            r["id"],
            r["id"].removeprefix("pc-"),
            r["name"].split(" (")[0].split(" and ")[0].casefold(),
        }
    ]
    if not matches:
        matches = [r for r in species if query and query in r["name"].casefold()]
    if len(matches) != 1:
        raise ValueError("use a species ID from --particles")
    row = matches[0]
    result = dict(
        id=row["id"],
        name=row["name"],
        identification=row["status"],
        current_evidence=row["why"],
        full_register="docs/registers/OBSERVABLES.json",
    )
    if row["id"] in by_register_id:
        entry = by_register_id[row["id"]]
        result["elementary_candidate"] = entry
        group_name, group = next(
            (key, group) for key, group in shortlist["group_tests"].items()
            if entry["id"] in group["members"]
        )
        result["group_test"] = {
            "group": group["title"],
            "finding": group["finding"],
            "deciding_readout": group["deciding_readout"],
            "evidence": str((HERE / "particle_search" / group_name / "README.md").relative_to(ROOT)),
        }
        if row["id"] == "pc-gluon":
            result["colour_current_basis"] = shortlist["gluon_basis"]
    if channel:
        result["selected_channel"] = {
            "name": channel["label"], "SM_target_charge_in_e": channel["charge"],
            "observer_record": channel["record"],
        }
    if gluon_component:
        result["selected_colour_current"] = gluon_component
    if row["id"] in ("pc-e", "pc-mu", "pc-tau"):
        candidates = json.loads(path.read_bytes())["candidate_comparisons"]
        result["three_moving_negative_patterns"] = candidates["moving_patterns"]
        result["single_exception_guide_velocities"] = candidates[
            "guide_velocity_by_source"
        ]
        result["two_exception_guided_exchange"] = candidates[
            "two_identical_guide_exceptions"
        ]
        result["spacing_comparison"] = candidates[
            "heavy_minus_light_over_middle_minus_light"
        ]
        result["compiled_field_ratios_with_supplied_phase"] = candidates[
            "compiled_field_ratios"
        ]
    # Keep all species links in their existing authoritative register.
    result["model_evidence"] = [v for v in row["model"] if v.endswith("README.md")]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true")
    action.add_argument(
        "--particles",
        action="store_true",
        help="list the registered particle families and grades",
    )
    action.add_argument(
        "--particle", help="look up a species and the evidence for its identification"
    )
    action.add_argument(
        "--elementary",
        action="store_true",
        help="show every elementary Standard Model candidate, its measured records and the distinguishing test",
    )
    action.add_argument(
        "--word", help="read twelve digits (0, 1 or 2) in port-address order"
    )
    parser.add_argument(
        "--ports", type=int, choices=range(1, 5),
        help="with --word, list all sharp shapes sharing its orientation-blind histograms through this aperture size",
    )
    action.add_argument(
        "--formation-energy",
        nargs="+",
        metavar="ENERGY",
        help="find isolated-cell shapes at a mean energy or in an inclusive low/high interval",
    )
    args = parser.parse_args()
    if args.ports is not None and args.word is None:
        parser.error("--ports requires a twelve-digit --word")
    path = HERE / "catalogue.json"
    if args.elementary:
        print((HERE / "particle_search/elementary_candidates.json").read_text(), end="")
        return
    if args.formation_energy is not None:
        if len(args.formation_energy) > 2:
            parser.error("give one energy or two ends of an energy interval")
        try:
            ends = [Fraction(value) for value in args.formation_energy]
        except (ValueError, ZeroDivisionError):
            parser.error("give finite energies as decimals, integers or fractions")
        low, high = ends[0], ends[-1]
        if low > high:
            parser.error("the lower energy must be at most the upper energy")
        data = json.loads(path.read_bytes())
        matches = [
            row for row in data["shapes"] if low <= formation_energy(row) <= high
        ]
        print(
            json.dumps(
                dict(
                    mean_formation_energy_interval=[str(low), str(high)],
                    calibration="Isolated sharp cell, empty reference, native mismatch cost 8 in exchange units.",
                    compatible_shapes=len(matches),
                    compatible_port_words=sum(row[1] for row in matches),
                    shape_columns=data["shape_columns"],
                    shapes=matches,
                ),
                indent=2,
            )
        )
        return
    if args.particles or args.particle is not None:
        try:
            result = species_lookup(args.particle, path)
        except ValueError as error:
            parser.error(str(error))
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return
    if args.word is not None:
        if len(args.word) != 12 or any(c not in "012" for c in args.word):
            parser.error("a port record has twelve digits, each 0, 1 or 2")
        digits = np.array(list(map(int, args.word)))
        least = min(int(POWERS[list(turn)] @ digits) for turn in rotations())
        canonical = "".join(map(str, (least // POWERS) % 3))
        data = json.loads(path.read_bytes())
        row = next(r for r in data["shapes"] if r[0] == canonical)
        result = dict(zip(COLUMNS, row, strict=True))
        if args.ports is not None:
            from .particle_search.port_resolution import compatible_shapes

            matches = compatible_shapes([r[0] for r in data["shapes"]], canonical, args.ports)
            result["hidden_orientation_receiver"] = {
                "ports_read_together": args.ports,
                "compatible_sharp_shapes": len(matches),
                "shapes": matches,
            }
        print(json.dumps(result, indent=2))
        return
    data = build()
    if args.write:
        path.write_text(serialized(data))
    elif json.loads(path.read_bytes()) != json.loads(serialized(data)):
        raise ValueError("record catalogue differs from the reconstructed catalogue")
    print(json.dumps(data["sharp_cell"]))
    print(
        "Confined dimensions:",
        {
            k: v["total_confined_dimension"]
            for k, v in data["confined_one_load"].items()
        },
    )


if __name__ == "__main__":
    main()
