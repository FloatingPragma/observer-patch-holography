"""Compare an archived formed source with independently metered cold pickups."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (225151, 225163)
SHOTS = 2**18
RUNG = np.arange(3)
GROUND = np.eye(3)[0]
TOL = 2e-12
RESERVE = ordinary.COLD_STORE
TURNS = range(9)


def bank(rng, p):
    return counts(rng, p, SHOTS)


def rounds(p):
    return np.round(p, 12).tolist()


def chart(tags, charts, endpoint):
    row, _ = endpoint
    return charts[row, tags[endpoint]][0]


def rotation(ports, n, sector):
    block = slice(3 * sector, 3 * (sector + 1))
    return ordinary.sim.rotation(*ports, n)[block, block]


def work_tables(ports, tags, charts, a, b):
    """Resolve each count and each sharp incoming rung at both endpoints."""
    output = []
    for endpoint in (a, b):
        basis = chart(tags, charts, endpoint)
        turns = [
            basis.conj().T @ rotation(ports, n, tags[endpoint]) @ basis for n in TURNS
        ]
        for turn in turns:
            blank = heat.local_tables(GROUND, turn, 0)
            np.testing.assert_array_equal(blank[:, 1:, :], 0)
        output.append(
            np.array(
                [
                    [heat.local_tables(rung, turn, RESERVE) for rung in np.eye(3)]
                    for turn in turns
                ]
            )
        )
    return output


def path_apparatus(topology, by_row, ranges, tags, charts):
    paths = {}
    for key, survey in ranges.items():
        route = survey["route"]
        contacts = []
        for a, b in zip(route, route[1:]):
            ports, gateway = heat.contact(topology, by_row, a, b)
            contacts.append(
                {
                    "ports": ports,
                    "gateway": gateway,
                    "source_sector": tags[a],
                    "receiver_sector": tags[b],
                    "left_basis": chart(tags, charts, a),
                    "right_basis": chart(tags, charts, b),
                    "tables": work_tables(ports, tags, charts, a, b),
                }
            )
        paths[key] = contacts
    return paths


def one_booking(releases, weights, contact):
    left, right = contact["left_basis"], contact["right_basis"]
    same = contact["source_sector"] == contact["receiver_sector"]
    after_left, after_right = contact["tables"]
    posting = np.zeros(9)
    source, pickup = (
        np.zeros((9, 3, 3, ordinary.LEVELS)),
        np.zeros((9, 3, 3, ordinary.LEVELS)),
    )
    for release, weight in zip(releases.T, weights, strict=True):
        _, p_n = ordinary.count_law(release, right[:, 0] if same else np.zeros(3))
        p_entry = abs(left.conj().T @ release) ** 2
        posting += weight * p_n
        source += weight * np.einsum("n,e,neijk->nijk", p_n, p_entry, after_left)
        pickup += weight * np.einsum("n,nijk->nijk", p_n, after_right[:, 0])
    receiver_turn_paid = RESERVE - np.arange(ordinary.LEVELS)[None, None, :]
    for table in (source, pickup):
        np.testing.assert_allclose(table.sum(axis=(1, 2, 3)), posting, rtol=0, atol=TOL)
        np.testing.assert_array_equal(table * (heat.GAIN != receiver_turn_paid), 0)
    arrival = pickup.sum(axis=(0, 1, 3))
    return posting, source, pickup, arrival


def conditional_meter_bank(rng, table, posting, word_bank):
    drawn = np.zeros(table.shape[1:], dtype=np.int64)
    for p, sent, copies in zip(table, posting, word_bank, strict=True):
        if copies:
            drawn += counts(rng, p / sent, int(copies))
    return drawn


def ordinary_path(date, source, route, side):
    results = {}
    for key, release in (("formed", source), ("cold", route[0]["left_basis"][:, 0])):
        cursor, weights = release[:, None], [1]
        results[key] = []
        for i, contact in enumerate(route):
            word, left, right, weights = one_booking(cursor, weights, contact)
            cursor = contact["right_basis"]
            raw_gain = float(np.sum(right * (heat.GAIN > 0)))
            station_banks = {}
            for station in STATIONS:
                rng = np.random.default_rng(
                    [station, date, len(route), i, key == "cold"]
                )
                word_bank = bank(rng, word)
                left_bank = conditional_meter_bank(rng, left, word, word_bank)
                right_bank = conditional_meter_bank(rng, right, word, word_bank)
                station_banks[str(station)] = {
                    "posted_counts": word_bank.tolist(),
                    "source_material_and_reserve": left_bank.tolist(),
                    "pickup_material_and_reserve": right_bank.tolist(),
                }
                assert abs(
                    np.sum(right_bank * (heat.GAIN > 0)) / SHOTS - raw_gain
                ) < radius(SHOTS)
            results[key].append(
                {
                    "raw_gain_probability": round(raw_gain, 12),
                    "native_corrected_work_rungs": 0,
                    "banks": station_banks,
                }
            )
        assert len(results[key]) == (1 if side == "near" else 7)
    return results


def source_assay(date, stock, basis):
    p = abs(basis.conj().T @ stock) ** 2
    # The terminal material is real. The low and high energy lines of the
    # marked dial are conjugate, so their frequencies agree in expectation.
    np.testing.assert_allclose(p[0], p[2], rtol=0, atol=TOL)
    np.testing.assert_allclose(p @ RUNG, 1, rtol=0, atol=TOL)
    result = {}
    for i, (tag, dial) in enumerate((("formed", p), ("cold", GROUND))):
        panel = {}
        for station in STATIONS:
            sample = bank(np.random.default_rng([station, date, 225171, i]), dial)
            mean = int(sample @ RUNG) / SHOTS
            assert abs(mean - dial @ RUNG) < radius(SHOTS, width=2)
            panel[str(station)] = {"rung_counts": sample.tolist(), "mean_rungs": mean}
        admitted = all(r["mean_rungs"] > radius(SHOTS, width=2) for r in panel.values())
        result[tag] = {"admitted": admitted, "banks": panel}
    return p, result


def staged(date, formed, path, ports, baseline_count, matched_basis):
    steps = len(path) - 1
    arrival = float(heat.onward(steps)[-1])
    for cut in range(steps):
        assert heat.onward(steps, cut)[-1] == 0
    # Re-use the independently calibrated equal SWAP mixture. The source here
    # retains the recorded energy populations of its actual formed material.
    outputs = {}
    arms = {"formed": arrival * formed + (1 - arrival) * GROUND, "cold": GROUND}
    for arm_id, (key, placement) in enumerate(arms.items()):
        for n in TURNS:
            site_turn = matched_basis.conj().T @ rotation(ports, n, 1) @ matched_basis
            law = heat.local_tables(placement, site_turn, RESERVE)
            np.testing.assert_allclose(
                law.sum(axis=(1, 2)), placement, rtol=0, atol=TOL
            )
        turn = (
            matched_basis.conj().T @ rotation(ports, baseline_count, 1) @ matched_basis
        )
        p = heat.local_tables(placement, turn, RESERVE)
        panels = {}
        for station in STATIONS:
            rng = np.random.default_rng([station, date, steps, arm_id, 225181])
            draw = bank(rng, p)
            corrected = heat.corrected_histogram(draw, RESERVE)
            assert abs(corrected @ RUNG / SHOTS - placement @ RUNG) < radius(
                SHOTS, width=2
            )
            panels[str(station)] = {
                "pickup_material_and_reserve": draw.sum(axis=0).tolist(),
                "corrected_rung_counts": corrected.tolist(),
            }
        outputs[key] = {"delivered_rung_law": rounds(placement), "banks": panels}
    cut_banks = []
    for cut in range(steps):
        rng = np.random.default_rng([225189, date, steps, cut])
        read = heat.corrected_histogram(
            bank(rng, heat.local_tables(GROUND, turn, RESERVE)), RESERVE
        )
        np.testing.assert_array_equal(read, [SHOTS, 0, 0])
        cut_banks.append(read.tolist())
    return {"arms": outputs, "formed_single_cut_banks": cut_banks}


def matched_contact_calibration(path):
    findings = []
    for i, (a, b) in enumerate(zip(path, path[1:])):
        recorded = {}
        for rung in RUNG:
            incoming = np.kron(np.eye(3)[rung], GROUND)
            comparison = (
                heat.held_swap(np.outer(incoming, incoming)).diagonal().reshape(3, 3)
            )
            np.testing.assert_array_equal(comparison * (RUNG[:, None] + RUNG - rung), 0)
            rng = np.random.default_rng([225193, i, a[0], a[1], b[0], b[1], rung])
            reading = bank(rng, comparison)
            expected = 1 if rung == 0 else 0.5
            assert abs(reading[:, rung].sum() / SHOTS - expected) < radius(SHOTS)
            recorded[str(rung)] = reading.tolist()
        findings.append(recorded)
    return findings


def acquire():
    topology, archive, ranges, by_row, _ = heat.load_circuit()
    owners = topology["enrolled_owners"]
    endpoints = {pos for survey in ranges.values() for pos in survey["route"]}
    tags = {
        (row, port): owners[by_row[row]]["sector_word"] >> port & 1
        for row, port in endpoints
    }
    charts = {
        (row, sector): ordinary.chart(owners[by_row[row]], sector)
        for row, sector in sorted(
            {(r, 1) for r, _ in endpoints} | {(r, tags[r, p]) for r, p in endpoints}
        )
    }
    clear_source = heat.standard.calibration(owners[by_row[ordinary.SOURCE[0]]])[1]
    marked = [card for (_, sector), (_, card) in charts.items() if sector == 1]
    lo = max(
        c["measured_gap_rad"] - c["simultaneous_99pct_halfwidth_rad"] for c in marked
    )
    hi = min(
        c["measured_gap_rad"] + c["simultaneous_99pct_halfwidth_rad"] for c in marked
    )
    clear_lo = (
        min(r["measured_gap_rad"] for r in clear_source["adjacent_gap_readings"])
        - clear_source["simultaneous_99pct_halfwidth_rad"]
    )
    assert lo < hi < clear_lo
    assert len({c["gap_rad_per_reference_turn"] for c in marked}) == 1
    apparatus = path_apparatus(topology, by_row, ranges, tags, charts)
    dates = json.loads(ordinary.held.DESIGN.read_text())["held_parked_sweeps"]
    source_row, source_port = ordinary.SOURCE
    basis = charts[source_row, 1][0]
    panel = []

    def booking(**record):
        if record["lag"]:
            return
        date = record["start"]
        stock = ordinary.get_stock(topology, record, by_row[source_row], source_port, 1)
        populations, assay = source_assay(date, stock, basis)
        readings = {}
        for side, path in apparatus.items():
            end = ranges[side]["route"][-1]
            port_pair = path[-1]["ports"]
            count = int(record["native"][path[-1]["gateway"][0]]).bit_count()
            readings[side] = {
                "dated_baseline_posted_count": count,
                "ordinary": ordinary_path(date, stock, path, side),
                "staged": staged(
                    date,
                    populations,
                    ranges[side]["route"],
                    port_pair,
                    count,
                    charts[end[0], 1][0],
                ),
            }
        panel.append({"date": date, "source_assay": assay, "pickups": readings})

    replay = ordinary.routes.run(
        tuple(t - 1 for t in dates),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    assert len(panel) == len(dates)
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "held_source_heat_sha256": digest(heat.RECORDS),
        "custody_sha256": replay["fetched_records_sha256"],
        "verified_archive_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "source": ordinary.SOURCE,
        "shot_count": SHOTS,
        "references": {
            f"{row}/{sector}": card for (row, sector), (_, card) in charts.items()
        },
        "prior_clear_source_reference": clear_source,
        "independent_ranges": ranges,
        "matched_chart_reference_intersection": rounds([lo, hi]),
        "prior_clear_chart_lower_bound": round(clear_lo, 12),
        "matched_contact_calibration_counts": {
            name: matched_contact_calibration(survey["route"])
            for name, survey in ranges.items()
        },
        "contacts": {
            name: [
                {
                    k: row[k]
                    for k in ("ports", "gateway", "source_sector", "receiver_sector")
                }
                for row in rows
            ]
            for name, rows in apparatus.items()
        },
        "held_dates": panel,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = acquire()
    serialized = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(serialized)
    elif OUT.read_text() != serialized:
        raise SystemExit("The formed source receipt differs from the replay")
    print("Verified held formed-source energy assays and both pickup meters")
