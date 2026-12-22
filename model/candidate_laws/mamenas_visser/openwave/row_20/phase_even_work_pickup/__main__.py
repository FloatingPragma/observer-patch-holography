"""Compare native and retained source heat on the same ranged return addresses."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.large_slice.boson_search.two_hop_work import __main__ as standard
from ..ordinary_loop_pickup import __main__ as ordinary

HERE = Path(__file__).parent
RECORDS = HERE / "records.json"
STATIONS = (215071, 215081)
SHOTS = 2**20
TOL = 2e-12
RUNG = np.arange(3)
GAIN = RUNG[None, :, None] - RUNG[:, None, None]
E = np.eye(3, dtype=complex)
RELEASES = {
    "cold": E[:, 0],
    "hot": E[:, 2],
    "mirror_plus": (E[:, 0] + 1j * E[:, 2]) / np.sqrt(2),
    "mirror_minus": (E[:, 0] - 1j * E[:, 2]) / np.sqrt(2),
}


def numbers(values):
    return np.round(values, 12).tolist()


def load_circuit():
    topology, archive, selected, orientations, _, _ = ordinary.closed.enroll()
    *_, geometry = ordinary.circuit_carrier(topology, selected, orientations)
    cycle = geometry["cycle"]
    endpoints = {
        "near": ordinary.PICKUP,
        "far": ordinary.range_protocol.opposite_pickup(cycle),
    }
    ranges = ordinary.independent_ranges(cycle, endpoints)
    by_row = {o["row"]: i for i, o in enumerate(topology["enrolled_owners"])}
    components = ordinary.passive_components(topology)
    indices = {k: by_row[row] for k, (row, _) in endpoints.items()}
    source = by_row[ordinary.SOURCE[0]]
    assert indices["near"] in components[source]
    assert indices["far"] not in components[source]
    return topology, archive, ranges, by_row, endpoints


def contact(topology, by_row, a, b):
    o, p = a
    v, q = b
    if o == v:
        ports = tuple(sorted((p, q)))
        assert ports in ordinary.law.LABELLING
        return ports, None
    for i, (lhs, rhs, _, _, left_port, right_port, enabled) in enumerate(
        topology["enrolled_links"]
    ):
        ends = {
            (topology["enrolled_owners"][lhs]["row"], left_port),
            (topology["enrolled_owners"][rhs]["row"], right_port),
        }
        if ends == {a, b}:
            assert {lhs, rhs} == {by_row[o], by_row[v]}
            return (left_port, right_port), (i, enabled)
    raise ValueError(f"Unenrolled gateway from {a} to {b}")


def source_preparation(basis, seed):
    data = {}
    rng = np.random.default_rng(seed)
    for name, intended in RELEASES.items():
        # Separate sharp energy copy and phase analyzer. The release itself
        # does not pass through the sharp energy reader before the comparison.
        stock = basis @ intended
        rungs = abs(basis.conj().T @ stock) ** 2
        readers = (RELEASES["mirror_plus"], RELEASES["mirror_minus"])
        p = [abs(np.vdot(basis @ read, stock)) ** 2 for read in readers]
        copies = counts(rng, rungs, SHOTS)
        phases = rng.binomial(SHOTS, np.clip(p, 0, 1))
        data[name] = {
            "rung_counts": copies.tolist(),
            "mirror_analyzer_plus_counts": phases.tolist(),
            "mean_rungs": round(float((RUNG * copies).sum() / SHOTS), 12),
        }
    return data


def local_tables(placement, turn, reserve):
    table = ordinary.dial(placement, turn, reserve)
    paid = reserve - np.arange(ordinary.LEVELS)[None, None, :]
    assert not np.any(table * (GAIN != paid))
    return table


def native(topology, archive, by_row, endpoints, native_charts, path_contacts):
    source_row, source_port = ordinary.SOURCE
    owners = topology["enrolled_owners"]
    source = native_charts["source"][0]
    hot = source[:, 2]
    cold = source[:, 0]
    # An arbitrary eigenvector phase can differ between the two lines.
    np.testing.assert_allclose(
        np.outer(hot, hot.conj()), np.outer(cold.conj(), cold), rtol=0, atol=TOL
    )
    near_row, near_port = endpoints["near"]
    tag = owners[by_row[near_row]]["sector_word"] >> near_port & 1
    assert tag == owners[by_row[source_row]]["sector_word"] >> source_port & 1
    _, (active_index, enabled) = path_contacts["near"][0]
    assert enabled
    active = topology["enrolled_links"][active_index]
    _, (far_index, far_enabled) = path_contacts["far"][-1]
    assert not far_enabled
    far_left, far_right, _, _, far_p, far_q, _ = topology["enrolled_links"][far_index]
    dates = json.loads(ordinary.held.DESIGN.read_text())["held_parked_sweeps"]
    panel = []

    def booking(**datum):
        if datum["lag"]:
            return
        date = datum["start"]
        receiver = ordinary.get_stock(topology, datum, by_row[near_row], near_port, tag)
        np.testing.assert_allclose(receiver.imag, 0, rtol=0, atol=TOL)
        postings = {
            name: ordinary.count_law(source @ vector, receiver)
            for name, vector in RELEASES.items()
        }
        np.testing.assert_allclose(
            postings["hot"][1], postings["cold"][1], rtol=0, atol=TOL
        )
        record = {"date": date}
        for side, (row, port) in endpoints.items():
            basis = native_charts[side][0]
            idx = by_row[row]
            sector = owners[idx]["sector_word"] >> port & 1
            incoming = ordinary.get_stock(topology, datum, idx, port, sector)
            placement = abs(basis.conj().T @ incoming) ** 2
            local_postings = postings
            if side == "far":
                left_tag = owners[far_left]["sector_word"] >> far_p & 1
                right_tag = owners[far_right]["sector_word"] >> far_q & 1
                left_stock = ordinary.get_stock(
                    topology, datum, far_left, far_p, left_tag
                )
                right_stock = ordinary.get_stock(
                    topology, datum, far_right, far_q, right_tag
                )
                if left_tag != right_tag:
                    # The registered comparator treats distinct sectors as
                    # orthogonal, regardless of the local three coordinates.
                    right_stock = np.zeros_like(right_stock)
                far_posting = ordinary.count_law(left_stock, right_stock)
                local_postings = dict.fromkeys(RELEASES, far_posting)
            angles = (
                [
                    basis.conj().T @ ordinary.gateway_turn(active, n, sector) @ basis
                    for n in range(9)
                ]
                if side == "near"
                else [E] * 9
            )
            record[side] = {
                "dated_baseline_posted_count": int(
                    datum["native"][active_index if side == "near" else far_index]
                ).bit_count(),
                "reserves": {},
            }
            for reserve in ordinary.RESERVES:
                charts = np.array(
                    [local_tables(placement, turn, reserve) for turn in angles]
                )
                forecasts = {
                    name: np.einsum("n,nijk->ijk", weights, charts)
                    for name, (_, weights) in local_postings.items()
                }
                if side == "far":
                    for predicted in forecasts.values():
                        np.testing.assert_allclose(
                            predicted, charts[0], rtol=0, atol=TOL
                        )
                if reserve == 0:
                    assert not np.any(charts * (GAIN > 0))
                raw = {
                    name: float(np.sum(prob * (GAIN > 0)))
                    for name, prob in forecasts.items()
                }
                readings = {}
                for station in STATIONS:
                    rng = np.random.default_rng([station, date, row, reserve])
                    readings[str(station)] = {}
                    for name, (_, weights) in local_postings.items():
                        posted = counts(rng, weights, SHOTS)
                        draws = ordinary.meter_bank(rng, charts, posted).sum(axis=0)
                        assert not np.any(
                            draws * (GAIN != reserve - np.arange(ordinary.LEVELS))
                        )
                        n_raw = int(np.sum(draws * (GAIN > 0)))
                        assert abs(n_raw / SHOTS - raw[name]) < radius(SHOTS)
                        readings[str(station)][name] = {
                            "posted_count_histogram": posted.tolist(),
                            "incoming_outgoing_reserve_counts": draws.tolist(),
                        }
                record[side]["reserves"][str(reserve)] = {
                    "raw_gain_probability": {k: round(v, 12) for k, v in raw.items()},
                    "banks": readings,
                }
        panel.append(record)

    replay = ordinary.routes.run(
        tuple(date - 1 for date in dates),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    assert len(panel) == len(dates)
    return panel, replay


def held_swap(rho):
    """Keep the comparison branch in the delivered material, then forget the sign."""
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    plus = (np.eye(9) + swap) / 2
    minus = (np.eye(9) - swap) / 2
    result = plus @ rho @ plus + minus @ rho @ minus
    np.testing.assert_allclose(result, (rho + swap @ rho @ swap) / 2, rtol=0, atol=TOL)
    return result


def local_swap_calibration(path):
    data = []
    for step, (a, b) in enumerate(zip(path, path[1:])):
        banks = {}
        for rung in RUNG:
            on_left = np.kron(E[:, rung], E[:, 0])
            rho = held_swap(np.outer(on_left, on_left.conj()))
            joint = rho.diagonal().real.reshape(3, 3)
            np.testing.assert_allclose(
                joint * (RUNG[:, None] + RUNG - rung), 0, atol=TOL
            )
            rng = np.random.default_rng([215113, step, a[0], b[0], rung])
            readings = counts(rng, joint, SHOTS)
            assert abs(
                readings.sum(axis=0)[rung] / SHOTS - (1 if rung == 0 else 0.5)
            ) < radius(SHOTS)
            banks[str(rung)] = readings.tolist()
        data.append({"left_to_right": [a, b], "independent_marginals": banks})
    return data


def onward(steps, cut=None):
    """Diagonal probability of the excess-rung position under each retained contact."""
    stock = [Fraction(1), *[Fraction(0)] * steps]
    for step in range(steps):
        if cut != step:
            stock[step] = stock[step + 1] = (stock[step] + stock[step + 1]) / 2
    assert sum(stock) == 1
    return stock


def corrected_histogram(table, reserve):
    # The first occupation in these tables is after receipt and before the
    # separately paid local turn. Reconstruct it from the two final records.
    after_transport = RUNG[None, :, None] - (
        reserve - np.arange(ordinary.LEVELS)[None, None, :]
    )
    return np.array([int(np.sum(table * (after_transport == e))) for e in RUNG])


def retained(ranges, path_contacts, panel, charts):
    result = {}
    for side, survey in ranges.items():
        path = survey["route"]
        assert len(path) == len(set(path))
        steps = len(path) - 1
        arrived = onward(steps)[-1]
        assert arrived == Fraction(1, 2**steps)
        for cut in range(steps):
            assert onward(steps, cut)[-1] == 0
        final_ports, _ = path_contacts[side][-1]
        basis = charts[path[-1][0]][0]
        # Restore every possible final outgoing product turn on the matched
        # clear stock, with its own energy store, before reading the receiver.
        turns = [
            basis.conj().T @ ordinary.sim.rotation(*final_ports, n)[:3, :3] @ basis
            for n in range(9)
        ]
        features = {
            "calibrated_contacts": local_swap_calibration(path),
            "exact_arrival_fraction": str(arrived),
            "blocked_contact_arrival_fractions": ["0"] * steps,
            "dates": [],
        }
        for day in panel:
            count = day[side]["dated_baseline_posted_count"]
            words = {}
            for arm_id, (arm, source) in enumerate(RELEASES.items()):
                initial = abs(source) ** 2
                placement = float(arrived) * initial
                placement[0] += 1 - float(arrived)
                for reserve in ordinary.RESERVES:
                    for turn in turns:
                        table = local_tables(placement, turn, reserve)
                        np.testing.assert_allclose(
                            table.sum(axis=(1, 2)), placement, atol=TOL
                        )
                words[arm] = {"expected_delivered_rungs": numbers(placement)}
                for station in STATIONS:
                    rng = np.random.default_rng(
                        [station, day["date"], steps, arm_id, 215131]
                    )
                    reserve = ordinary.COLD_STORE
                    p = local_tables(placement, turns[count], reserve)
                    meter = counts(rng, p, SHOTS)
                    corrected = corrected_histogram(meter, reserve)
                    np.testing.assert_array_equal(corrected, meter.sum(axis=(1, 2)))
                    np.testing.assert_array_less(
                        np.abs(corrected / SHOTS - placement), radius(SHOTS)
                    )
                    words[arm][str(station)] = {
                        "material_and_reserve": meter.sum(axis=0).tolist(),
                        "corrected_receipt_rungs": corrected.tolist(),
                    }
            assert (
                words["mirror_plus"]["expected_delivered_rungs"]
                == words["mirror_minus"]["expected_delivered_rungs"]
            )
            cut_banks = {}
            for cut in range(steps):
                rng = np.random.default_rng([215139, day["date"], steps, cut])
                reserve = ordinary.COLD_STORE
                pop = np.array([1.0, 0.0, 0.0])
                p = local_tables(pop, turns[count], reserve)
                observed = corrected_histogram(counts(rng, p, SHOTS), reserve)
                np.testing.assert_array_equal(observed, [SHOTS, 0, 0])
                cut_banks[str(cut)] = observed.tolist()
            features["dates"].append(
                {
                    "date": day["date"],
                    "preserved_local_word_count": count,
                    "banks": words,
                    "hot_single_contact_cut_banks": cut_banks,
                }
            )
        result[side] = features
    return result


def acquire():
    topology, archive, ranges, by_row, endpoints = load_circuit()
    owners = topology["enrolled_owners"]
    contact_paths = {
        name: [
            contact(topology, by_row, a, b)
            for a, b in zip(heading["route"], heading["route"][1:])
        ]
        for name, heading in ranges.items()
    }
    match = {
        row: standard.calibration(owners[by_row[row]])
        for row in sorted(
            {r for heading in ranges.values() for r, _ in heading["route"]}
        )
    }
    assert len({card["model_gap_rad"] for _, card in match.values()}) == 1
    native_charts = {
        name: ordinary.chart(
            owners[by_row[row]], owners[by_row[row]]["sector_word"] >> port & 1
        )
        for name, (row, port) in {"source": ordinary.SOURCE, **endpoints}.items()
    }
    panel, replay = native(
        topology, archive, by_row, endpoints, native_charts, contact_paths
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "custody_sha256": replay["fetched_records_sha256"],
        "archive_comparison_and_terminal_bits_checked": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "source": ordinary.SOURCE,
        "endpoints": endpoints,
        "shots_per_bank": SHOTS,
        "ranging": ranges,
        "native_meter_axes": ["entry_rung", "exit_rung", "remaining_reserve"],
        "staged_meter_axes": ["exit_rung", "remaining_reserve"],
        "native_source_preparation": source_preparation(
            native_charts["source"][0], 215099
        ),
        "matched_source_preparation": source_preparation(
            match[ordinary.SOURCE[0]][0], 215101
        ),
        "native_local_references": {k: v[1] for k, v in native_charts.items()},
        "matched_clear_rung_references": {str(k): v[1] for k, v in match.items()},
        "ordinary_product_deliveries": panel,
        "staged_conserved_rung_deliveries": retained(
            ranges, contact_paths, panel, match
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = acquire()
    serialized = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        RECORDS.write_text(serialized)
    elif RECORDS.read_text() != serialized:
        raise SystemExit("The source heat receipt differs from the replay")
    print("Verified source heat and the two independently ranged pickup meters")
