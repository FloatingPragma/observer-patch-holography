"""Compare a closed optical return with archived sign and material readings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways
from .....gravity_geometry.row28_level.level202_gateway import check
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes
from ..gateway_gauss.__main__ import OUT as GAUSS_RECEIPT


HERE = Path(__file__).parent
ARCHIVE = HERE / "archive.json"
RECEIPT = HERE / "receipt.json"
TOL = 2e-12
RESOLUTION = 1e-8


def enroll():
    data = json.loads((check.HERE / "inputs.json").read_text())
    check.verify_inputs(data)
    cfg = {"root_neighbor": data["root_neighbors"], "root_reciprocal_slot": data["root_reverse_slots"]}
    ports = certified_gateways(cfg, 202)
    original = json.loads(routes.CENSUS.read_text())
    source = json.loads(routes.SOURCE.read_text())
    extra = json.loads(ARCHIVE.read_text())
    assert extra["s3_uri"] == source["s3_uri"] and extra["etag"] == source["etag"]
    widths = {"owners": 52, "words": 2, "signs": 33, "clicks": 4}
    old_row = source["bands"][0][0]
    for name, item in extra["ranges"].items():
        kind, row, *date = name.split("-")
        anchor = source["ranges"]["-".join((kind, str(old_row), *date))]
        width = widths[kind]
        assert item["size"] == width
        assert item["byte_start"] == anchor["byte_start"] + (int(row) - old_row) * width
    cycle_receipt = json.loads(GAUSS_RECEIPT.read_text())["support_and_control"]["geometry_control"]
    cycle = [tuple(map(int, edge)) for edge in cycle_receipt["oriented_cycle_addresses"]]
    assert len(cycle) == 6 and all(e[1] == f[0] for e, f in zip(cycle, cycle[1:] + cycle[:1], strict=True))

    owners = list(original["enrolled_owners"])
    for first, last in extra["bands"]:
        assert first == last
        address = int(extra["ranges"][f"owners-{first}"]["hex"], 16)
        word = int(sim.source_words(202, (address,), "native")[0])
        clock = next(q for q in range(12) if q not in ports(address))
        owners.append({"row": first, "address": str(address), "sector_word": word,
                       "internal_clock_port": clock, "role": "return"})
    owners.sort(key=lambda o: int(o["address"]))
    addresses = [int(o["address"]) for o in owners]
    index = {a: i for i, a in enumerate(addresses)}
    links, outside = [], []
    for ix, owner in enumerate(addresses):
        active_degree = 0
        for slot in range(3):
            other, back = peer(cfg, 202, owner, slot)
            assert peer(cfg, 202, other, back) == (owner, slot)
            a, b = (owner, other) if owner < other else (other, owner)
            p, q = (ports(owner)[slot], ports(other)[back]) if owner < other else (ports(other)[back], ports(owner)[slot])
            active = not np.array_equal(sim.rotation(p, q, 1), np.eye(6))
            active_degree += int(active)
            if other not in index:
                assert not active
                outside.append([ix, slot, p, q])
            elif owner < other:
                links.append([index[a], index[b], slot, back, p, q, active])
        assert active_degree == 1

    by_crossing = {frozenset((addresses[a], addresses[b])): i for i, (a, b, *_) in enumerate(links)}
    cycle_idx = [by_crossing[frozenset(edge)] for edge in cycle]
    orientations = np.array([1 if a < b else -1 for a, b in cycle])
    sharp_sectors = [((owners[a]["sector_word"] >> p) & 1, (owners[b]["sector_word"] >> q) & 1)
                     for a, b, _, _, p, q, _ in (links[i] for i in cycle_idx)]
    mixed = [i for i, (s, t) in enumerate(sharp_sectors) if s != t]
    assert mixed == [3, 4, 5]
    source["bands"].extend(extra["bands"])
    source["ranges"].update(extra["ranges"])
    return (dict(original, enrolled_owners=owners, enrolled_links=links, exterior_identity_gateways=outside),
            source, cycle_idx, orientations, sharp_sectors, mixed)


def calibrate_marked(owner):
    n = 3
    word = owner["sector_word"]
    edge = next(e for e in law.LABELLING if all(word >> p & 1 for p in e))
    phi = np.sqrt(n / 2)
    gamma, delta = law.cell_seam_terms(edge)
    phases, basis = np.linalg.eigh((-law.THETA * (1j * phi * gamma + phi**2 * delta))[3:, 3:])
    turn = sim.rotation(*edge, n)[3:, 3:]
    gap = float(phases[1] - phases[0])
    np.testing.assert_allclose(np.diff(phases), gap, atol=TOL, rtol=0)
    np.testing.assert_allclose(turn @ basis, basis * np.exp(-1j * phases), atol=TOL, rtol=0)
    shots = 2**19
    radius = np.arcsin(2 * np.sqrt(np.log(2 * 4 / .01) / shots))
    rng = np.random.default_rng(owner["row"] + 823)
    states = (basis[:, 0] + basis[:, 1]) / np.sqrt(2)
    analyzers = [(basis[:, 0] + h * basis[:, 1]) / np.sqrt(2) for h in (1, -1j)]
    counts = rng.binomial(shots, [abs(np.vdot(f, turn @ states))**2 for f in analyzers])
    x, y = 2 * counts / shots - 1
    estimate = float(np.arctan2(y, x))
    assert abs(estimate-gap) < radius
    return basis, {"owner": owner["row"], "seam": list(edge), "reference_count": n, "independent_shots": shots,
                   "X_and_Y_plus_counts": counts.tolist(), "gap_rad_per_reference_turn": round(gap, 12),
                   "measured_gap_rad": round(estimate, 12), "simultaneous_99pct_halfwidth_rad": round(float(radius), 12)}


def work_ledger(turns, basis):
    # These conditional local turn meters use an independent fine store on
    # each repetition. The table is indexed by incoming measured rung.
    material_change = np.arange(3)[:, None, None] - np.arange(3)[None, None, :]
    supply = COLD_STORE - np.arange(LEVELS)[None, :, None]
    values = []
    for turn in turns:
        u = basis.conj().T @ turn @ basis
        lift = store_lift(u)
        law_by_rung = abs(lift[:, COLD_STORE::LEVELS].reshape(3, LEVELS, 3))**2
        np.testing.assert_allclose(law_by_rung.sum(axis=(0, 1)), 1, atol=TOL, rtol=0)
        np.testing.assert_array_equal(law_by_rung * (material_change-supply), 0)
        values.append(np.array([(law_by_rung * field).sum(axis=(0, 1))
                                for field in (material_change > 0, material_change, supply)]))
    return values


def run():
    topology, source, indices, sign, sectors, mixed = enroll()
    owners = topology["enrolled_owners"]
    links = [topology["enrolled_links"][i] for i in indices]
    descriptions = [{"endpoints": [[owners[a]["row"], p], [owners[b]["row"], q]][::direction],
                     "sectors": list(sector)[::direction], "active": active}
                    for (a, b, _, _, p, q, active), sector, direction in zip(links, sectors, sign, strict=True)]
    # Earliest same-sector active return, after the two illuminated exits.
    assert sectors[2] == (1, 1) and links[2][-1]
    a, b, _, _, p, q, _ = links[2]
    monitor_site, monitor_port = (b, q) if sign[2] == 1 else (a, p)
    basis, calibration = calibrate_marked(owners[monitor_site])
    turns = [sim.rotation(p, q, n)[3:, 3:] for n in range(9)]
    tables = work_ledger(turns, basis)
    held_doc = json.loads(held.DESIGN.read_text())
    starts = tuple(s - 1 for s in held_doc["held_parked_sweeps"])
    readings = []
    sums = np.zeros(3)
    peak_read = np.zeros(3)

    def record_booking(**row):
        baseline, parked = (np.asarray(row[key])[indices] for key in ("native", "parked"))
        before, after = (np.asarray(row[key])[indices] for key in ("probabilities", "parked_probabilities"))
        np.testing.assert_array_equal(before[mixed], .5 * np.ones(len(mixed)))
        np.testing.assert_array_equal(after[mixed], before[mixed])
        np.testing.assert_array_equal(parked[2:], baseline[2:])
        np.testing.assert_array_equal(after[2:], before[2:])
        delta = sign * (after - before)
        projected = float((delta[0] + delta[1]) / 6)
        # Only a constant cochain is divergence-free on this isolated
        # oriented cycle. Histories are paired by public appointments.
        np.testing.assert_allclose(np.sum((delta - projected)**2),
                                   np.sum(delta**2) - 6*projected**2, atol=TOL, rtol=0)
        np.testing.assert_allclose(4 * projected**2, np.sum((delta[2:] - projected)**2),
                                   atol=TOL, rtol=0)
        n = int(baseline[2]).bit_count()
        outgoing = [row[k][monitor_site, monitor_port] for k in ("native_material", "parked_material")]
        np.testing.assert_array_equal(outgoing[0], outgoing[1])
        on_rungs = abs(basis.conj().T @ outgoing[0])**2
        original = turns[n].conj().T @ outgoing[0]
        incoming_rungs = abs(basis.conj().T @ original)**2
        raw_uptake, material_delta, paid = tables[n] @ incoming_rungs
        np.testing.assert_allclose(material_delta, paid, atol=TOL, rtol=0)
        sums[:] += [projected**2, np.sum(delta**2), 4 * projected**2]
        peak_read[:] = np.maximum(peak_read, [abs(delta[0]-delta[1]), abs(projected), raw_uptake])
        readings.append({"start": row["start"], "lag": row["lag"],
                         "oriented_minus_probability_contrasts": np.round(delta, 12).tolist(),
                         "raw_words_baseline_and_parked": [baseline.tolist(), parked.tolist()],
                         "circulating_forecast": round(projected, 12),
                         "marked_return_both_terminal_rung_probabilities": np.round(on_rungs, 12).tolist(),
                         "marked_return_both_raw_gain_probability": round(float(raw_uptake), 12),
                         "marked_return_both_material_change_and_local_work": np.round([material_delta, paid], 12).tolist(),
                         "marked_return_observer_native_clock_visits": round(float(row["clocks"][monitor_site]), 8)})

    replay = routes.run(starts, topology=topology, source=source, record_booking=record_booking)
    assert len(readings) == 320 and peak_read[2] > RESOLUTION
    raw_changing = sum(x["raw_words_baseline_and_parked"][0] != x["raw_words_baseline_and_parked"][1]
                       for x in readings)
    projected_nonzero = sum(abs(x["circulating_forecast"]) > RESOLUTION for x in readings)
    disagreement = sum(abs(x["oriented_minus_probability_contrasts"][0] -
                           x["oriented_minus_probability_contrasts"][1]) > RESOLUTION for x in readings)
    # Same reader distinguishes separately prepared ground and one-rung states.
    reference = abs(basis.conj().T @ basis[:, :2])**2
    np.testing.assert_allclose(np.arange(3) @ reference, [0., 1.], atol=TOL, rtol=0)
    return {"extra_archive_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "route_census_sha256": sha256(routes.CENSUS.read_bytes()).hexdigest(),
            "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
            "archive_replay_distinct_comparison_bits": replay["original_distinct_comparison_bits_checked"],
            "archive_replay_detector_bits": replay["original_terminal_bits_checked"],
            "ordered_native_cycle": descriptions, "mixed_sector_cycle_contacts_zero_based": mixed,
            "active_return_meter": calibration, "prepared_ground_and_one_rung_reference_reading": [0, 1],
            "summary": {"held_appointments": len(readings), "cycle_word_changes": raw_changing,
                        "return_word_and_probability_changes": 0, "projected_nonzero_appointments": projected_nonzero,
                        "unequal_observed_incoming_and_outgoing_appointments": disagreement,
                        "peak_illuminated_difference_and_forecast_and_raw_rung_gain": np.round(peak_read, 12).tolist(),
                        "squared_circulation_and_squared_data_and_dark_forecast_error": np.round(sums, 12).tolist(),
                        "source_dependent_return_material_and_unpaid_gain": [0, 0]},
            "appointments": readings}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_text()):
        raise SystemExit("The archived closed return does not match the saved receipt")
    print(report["summary"])
