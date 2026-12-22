"""Test a local work key from the order of a native triangle on an archived circuit."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.large_slice.boson_search import photon_routes_held as held
from ...row_11.large_slice.boson_search import photon_routes_replay as routes
from ...row_11.large_slice.boson_search.closed_return import __main__ as closed
from ...row_11.large_slice.boson_search.cross_owner_field.__main__ import (
    PICKUP,
    SOURCE,
    circuit_carrier,
)
from ...row_11.large_slice.boson_search.native_absorption.__main__ import meter
from ...row_11.large_slice.mass_calibration_leptons.bridge_work import (
    COLD_STORE,
    LEVELS,
    store_lift,
)
from ..independent_rod import measure as survey
from ..local_work_pickup import __main__ as range_protocol
from ..relay_cut import __main__ as relay

HERE = Path(__file__).parent
OUT = HERE / "records.json"
SEAM_CYCLE = ((0, 7), (7, 10), (0, 10))
STATIONS = (204171, 204181)
SOURCE_ARMS = ("forward", "reverse", "blank")
LAPS = 3
CAL_COUNT = 3
SHOTS = 2**22
TOL = 2e-12
RUNG = np.arange(3)
RESERVES = (COLD_STORE, 0)


def gateway_turn(link, n, sector):
    return sim.rotation(*link[4:6], n)[
        3 * sector : 3 * (sector + 1), 3 * sector : 3 * (sector + 1)
    ]


def passive_components(topology):
    """Check that no external gate adds an undeclared active boundary."""
    visible = topology["enrolled_owners"]
    active = {i: {i} for i in range(len(visible))}
    for e in topology["enrolled_links"]:
        lhs, rhs, _, _, p, q, enabled = e
        if enabled:
            active[lhs].add(rhs)
            active[rhs].add(lhs)
        else:
            for n in range(9):
                np.testing.assert_array_equal(sim.rotation(p, q, n), np.eye(6))
    for _, _, p, q in topology["exterior_identity_gateways"]:
        for n in range(9):
            np.testing.assert_array_equal(sim.rotation(p, q, n), np.eye(6))
    assert all(len(peers) <= 2 for peers in active.values())
    return active


def get_stock(topology, record, site, port, tag):
    rays = record["native_material"][site, port]
    for i, edge in enumerate(topology["enrolled_links"]):
        a, b, _, _, p, q, enabled = edge
        if enabled and (site, port) in ((a, p), (b, q)):
            n = int(record["native"][i]).bit_count()
            return gateway_turn(edge, n, tag).conj().T @ rays
    return rays.copy()


def source_repeats(topology, record, source_index, tags, order):
    stocks = np.array(
        [
            get_stock(topology, record, source_index, p, tag)
            for p, tag in enumerate(tags)
        ]
    )
    if order == "blank":
        return stocks[SOURCE[1]]
    for _ in range(LAPS):
        for p, q in SEAM_CYCLE if order == "forward" else SEAM_CYCLE[::-1]:
            turn = sim.rotation(p, q, CAL_COUNT)
            for port in (p, q):
                k = 3 * tags[port]
                stocks[port] = turn[k : k + 3, k : k + 3].real @ stocks[port]
    return stocks[SOURCE[1]]


def count_law(source, receiver):
    minus = float(np.clip((1 - abs(np.vdot(source, receiver)) ** 2) / 2, 0, 1))
    weights = np.array(
        [comb(8, n) * minus**n * (1 - minus) ** (8 - n) for n in range(9)]
    )
    return minus, weights


def chart(owner, sector):
    edge = next(
        e
        for e in law.LABELLING
        if all(owner["sector_word"] >> p & 1 == sector for p in e)
    )
    scale = np.sqrt(CAL_COUNT / 2)
    gamma, delta = law.cell_seam_terms(edge)
    block = slice(3 * sector, 3 * (sector + 1))
    phase, basis = np.linalg.eigh(
        (-law.THETA * (1j * scale * gamma + scale**2 * delta))[block, block]
    )
    turn = sim.rotation(*edge, CAL_COUNT)[block, block]
    np.testing.assert_allclose(
        turn @ basis, basis * np.exp(-1j * phase), atol=TOL, rtol=0
    )
    gap = float(np.diff(phase)[0])
    np.testing.assert_allclose(np.diff(phase), gap, atol=TOL)
    ket = (basis[:, 0] + basis[:, 1]) / np.sqrt(2)
    analyzers = [(basis[:, 0] + h * basis[:, 1]) / np.sqrt(2) for h in (1, -1j)]
    probability = [abs(np.vdot(reader, turn @ ket)) ** 2 for reader in analyzers]
    bank = np.random.default_rng([owner["row"], 203603]).binomial(SHOTS, probability)
    measured = float(np.arctan2(*(2 * bank / SHOTS - 1)[::-1]))
    error = float(np.arcsin(2 * np.sqrt(2) * radius(SHOTS)))
    assert abs(measured - gap) < error
    return basis, {
        "owner": owner["row"],
        "seam": edge,
        "reference_count": CAL_COUNT,
        "independent_shots": SHOTS,
        "X_and_Y_plus_counts": bank.tolist(),
        "gap_rad_per_reference_turn": round(gap, 12),
        "measured_gap_rad": round(measured, 12),
        "simultaneous_99pct_halfwidth_rad": round(error, 12),
    }


def dial(placement, turn, reserve):
    bank = abs(store_lift(turn)[:, reserve::LEVELS].reshape(3, LEVELS, 3)) ** 2
    gains = RUNG[:, None, None] - RUNG[None, None, :]
    payment = reserve - np.arange(LEVELS)[None, :, None]
    np.testing.assert_allclose(bank.sum(axis=(0, 1)), 1, atol=TOL, rtol=0)
    np.testing.assert_array_equal(bank * (gains - payment), 0)
    # Bin as incoming, outgoing and remaining local reserve. Each table is
    # a readout on stocks with the same first, sharp material measurement.
    p = bank.transpose(2, 0, 1) * placement[:, None, None]
    np.testing.assert_allclose(p.sum(), 1, atol=TOL, rtol=0)
    return p


def meter_bank(rng, conditional, count_counts):
    return np.array(
        [
            counts(rng, table, int(n))
            for table, n in zip(conditional, count_counts, strict=True)
        ]
    )


def independent_ranges(cycle, endpoints):
    graph = survey.graph(
        [r["owner"] for r in cycle], [tuple(map(tuple, r["gateway"])) for r in cycle]
    )
    tree = survey.shortest_routes(graph, SOURCE)
    result = {}
    for name, target in endpoints.items():
        path = survey.path_to(SOURCE, target, tree)
        banks = {}
        for leg, p in enumerate((path, path[::-1])):
            assert all(b in graph[a] for a, b in zip(p, p[1:]))
            banks[str(leg)] = {
                "echo": relay.echo(p, np.random.default_rng([204191, leg, target[0]])),
                "marker": relay.marker(
                    p, np.random.default_rng([204193, leg, target[0]])
                ),
            }
        result[name] = {"route": path, "ranges": banks}
    return result


def distance(a, b):
    return float(np.abs(a - b).sum() / 2)


def rounded(array):
    return np.round(array, 12).tolist()


def reports(topology, archive, dates, locations, active_edge, calibrated):
    owners = topology["enrolled_owners"]
    by_row = {item["row"]: i for i, item in enumerate(owners)}
    sectors = (
        np.array([o["sector_word"] for o in owners])[:, None] >> np.arange(12)
    ) & 1
    source_index = by_row[SOURCE[0]]
    data = []
    g = RUNG[:, None, None] < RUNG[None, :, None]
    near_idx, near_port = by_row[PICKUP[0]], PICKUP[1]
    near_tag = sectors[near_idx, near_port]
    assert near_tag == sectors[source_index, SOURCE[1]]

    def dated(**record):
        if record["lag"]:
            return
        day = record["start"]
        ray = {
            k: source_repeats(topology, record, source_index, sectors[source_index], k)
            for k in SOURCE_ARMS
        }
        other = get_stock(topology, record, near_idx, near_port, near_tag)
        laws = {k: count_law(v, other) for k, v in ray.items()}
        row = {
            "date": day,
            "fresh_native_minus_probability": {
                k: round(v[0], 12) for k, v in laws.items()
            },
            "banks": {},
        }
        for name, (owner, port) in locations.items():
            basis, _details = calibrated[name]
            idx = by_row[owner]
            tag = sectors[idx, port]
            incoming = get_stock(topology, record, idx, port, tag)
            before = np.abs(basis.conj().T @ incoming) ** 2
            active_turns = (
                [
                    basis.conj().T @ gateway_turn(active_edge, n, tag) @ basis
                    for n in range(9)
                ]
                if name == "near"
                else [np.eye(3)] * 9
            )
            exact = {}
            banks = {}
            for j, reserve in enumerate(RESERVES):
                conditional = np.array([dial(before, u, reserve) for u in active_turns])
                # No live source enters the local meter after the posted count.
                # Its shadow reconstructs the entire material/store law by
                # independent sampling of each exact stored count.
                p = {
                    k: np.einsum("n,nijk->ijk", pair[1], conditional)
                    for k, pair in laws.items()
                }
                if name == "far":
                    np.testing.assert_allclose(
                        p["forward"], p["reverse"], atol=TOL, rtol=0
                    )
                if reserve == 0:
                    for law_given_key in p.values():
                        assert np.sum(law_given_key * g) == 0
                parked = dial(before, np.eye(3), reserve)
                assert (parked * g).sum() == 0
                # Strictly positive corrected gain has an empty support.
                corrected = (
                    RUNG[None, :, None] - RUNG[:, None, None]
                    > reserve - np.arange(LEVELS)[None, None, :]
                )
                assert all(not np.any(c * corrected) for c in conditional)
                raw_key = {k: float(np.sum(p[k] * g)) for k in SOURCE_ARMS}
                terminal = [p[k].sum(axis=(0, 2)) for k in SOURCE_ARMS]
                decode_forward = p["forward"] >= p["reverse"]
                exact[str(reserve)] = {
                    "gain_probability": {
                        k: round(value, 12) for k, value in raw_key.items()
                    },
                    "terminal_rung_TV": round(distance(*terminal[:2]), 12),
                    "joint_meter_TV": round(distance(p["forward"], p["reverse"]), 12),
                    "equal_prior_key_accuracy": round(
                        0.5 + distance(p["forward"], p["reverse"]) / 2, 12
                    ),
                    "conditioned_work_support": [
                        int(np.count_nonzero(c)) for c in conditional
                    ],
                    "maximum_corrected_gain_probability": 0,
                    "joint_meter_by_source": {k: rounded(v) for k, v in p.items()},
                }
                for station in STATIONS:
                    rng = np.random.default_rng([station, day, owner, port, j])
                    earned = {}
                    ideal = {}
                    joint_read = {}
                    for k, law_by_count in laws.items():
                        posted = counts(rng, law_by_count[1], SHOTS)
                        fresh = meter_bank(rng, conditional, posted)
                        shadow = meter_bank(rng, conditional, posted)
                        assert not np.any(fresh * corrected)
                        assert not np.any(shadow * corrected)
                        joint_read[k] = fresh.sum(axis=0)
                        ideal[k] = counts(rng, p[k], SHOTS)
                        earned[k] = {
                            "count_n": posted.tolist(),
                            "native_meter_by_count": fresh.tolist(),
                            "shadow_meter_by_count": shadow.tolist(),
                        }
                        observed = float(np.sum(joint_read[k] * g)) / SHOTS
                        assert abs(observed - raw_key[k]) < radius(SHOTS)
                        observed_shadow = float(np.sum(shadow.sum(axis=0) * g)) / SHOTS
                        assert abs(observed_shadow - observed) < 2 * radius(SHOTS)
                        np.testing.assert_array_less(
                            np.abs(joint_read[k] - ideal[k]) / SHOTS,
                            2 * radius(SHOTS),
                        )
                    correct = [
                        int(joint_read["forward"][decode_forward].sum()),
                        int(joint_read["reverse"][~decode_forward].sum()),
                    ]
                    accuracy = sum(correct) / (2 * SHOTS)
                    assert abs(
                        accuracy - exact[str(reserve)]["equal_prior_key_accuracy"]
                    ) < radius(SHOTS)
                    banks.setdefault(str(station), {})[str(reserve)] = {
                        "native_and_posted_word_replay": earned,
                        "independent_meter_forecast": {
                            k: v.tolist() for k, v in ideal.items()
                        },
                        "correct_key_guesses_in_balanced_panel": correct,
                        "parked": counts(rng, parked, SHOTS).tolist(),
                    }
            row["banks"][name] = {"forecast": exact, "records": banks}
        data.append(row)

    replay = routes.run(
        tuple(day - 1 for day in dates),
        topology=topology,
        source=archive,
        record_booking=dated,
    )
    assert len(data) == len(dates)
    return data, replay


def acquire():
    topology, archive, indices, direction, _, _ = closed.enroll()
    *_, geometry = circuit_carrier(topology, indices, direction)
    cycle = geometry["cycle"]
    endpoints = {"near": PICKUP, "far": range_protocol.opposite_pickup(cycle)}
    by_row = {item["row"]: i for i, item in enumerate(topology["enrolled_owners"])}
    components = passive_components(topology)
    assert by_row[PICKUP[0]] in components[by_row[SOURCE[0]]]
    assert by_row[endpoints["far"][0]] not in components[by_row[SOURCE[0]]]
    (edge,) = [
        e
        for e in topology["enrolled_links"]
        if {e[0], e[1]} == components[by_row[SOURCE[0]]] and e[-1]
    ]
    calibrated = {}
    for name, (owner, port) in endpoints.items():
        card = topology["enrolled_owners"][by_row[owner]]
        calibrated[name] = chart(card, card["sector_word"] >> port & 1)
    assert all(tuple(sorted(e)) in law.LABELLING for e in SEAM_CYCLE)
    dates = json.loads(held.DESIGN.read_text())["held_parked_sweeps"]
    panel, replay = reports(topology, archive, dates, endpoints, edge, calibrated)
    near_basis = calibrated["near"][0]
    prepared = np.einsum("i,j,k->ijk", np.eye(3)[0], np.eye(3)[1], np.eye(3)[0])
    ground = np.einsum("i,j,k->ijk", *[np.eye(3)[0]] * 3)
    prepared_positive = []
    control_rng = np.random.default_rng(204207)
    for n in range(9):
        turn = near_basis.conj().T @ gateway_turn(edge, n, 1) @ near_basis
        control = [
            meter(v, turn, True)["positive_corrected"] for v in (prepared, ground)
        ]
        np.testing.assert_allclose(control, [0.5, 0.0], atol=TOL, rtol=0)
        observed = control_rng.binomial(SHOTS, control)
        np.testing.assert_array_less(np.abs(observed / SHOTS - control), radius(SHOTS))
        prepared_positive.append(observed.tolist())
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "archive_census_sha256": digest(closed.ARCHIVE),
        "custody_sha256": replay["fetched_records_sha256"],
        "archive_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "meter_axes": ["entry_material", "exit_material", "exit_reserve"],
        "source": SOURCE,
        "pickups": endpoints,
        "source_seam_order": SEAM_CYCLE,
        "source_laps": LAPS,
        "source_count_each_turn": CAL_COUNT,
        "stations": STATIONS,
        "starts_per_bank": SHOTS,
        "active_owner_components": {
            str(topology["enrolled_owners"][i]["row"]): sorted(
                topology["enrolled_owners"][j]["row"] for j in peers
            )
            for i, peers in components.items()
        },
        "independent_ranges": independent_ranges(cycle, endpoints),
        "calibrated_dials": {k: v[1] for k, v in calibrated.items()},
        "prepared_retained_and_blank_corrected_counts": prepared_positive,
        "dates": panel,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    result = acquire()
    serialized = json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
    if opts.write:
        OUT.write_text(serialized)
    elif OUT.read_text() != serialized:
        raise SystemExit("The ordinary-loop receipt differs from the replay")
    print("Verified both receiver meters on all archived source dates")
