"""Read signed cold daughter graphs while withholding all target masses."""

import argparse
import gzip
from hashlib import sha256
from itertools import permutations
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...clock_readout import angle_read
from ...row_09.current_attachment.__main__ import actual_source
from ...row_09.native_energy_transfer import __main__ as clock
from ...row_24.current_coincidence.measure import bank
from ..advance_history_reconstruction.measure import FAMILY, contains, limits
from ..advance_meter_order.measure import material_from_archive
from ..native_service_memory.measure import face_setup
from ..neutral_helicity_order import measure as helicity
from ..current_probe_tradeoff import measure as source
from ..terminal_impulse_daughter import measure as impulse

HERE = Path(__file__).resolve().parent
HELD, FACE, LAW = helicity.HELD, helicity.FACE, helicity.FACE.law
SEEDS = (116503, 116507)
EXPOSURES = 2
TRIALS = 2**24
RAMSEY = 2**26
FLOOR = .05
TOL = 2e-12
ARMS = ("posted_cold", "retained_cold", "external_neutral", "resonant_router")
SIGNS = ("plus", "minus", "no_swap_read")
PLACEMENTS = (0, 1)
ZERO = impulse.READINGS.index((0, 0, 0))
MOVE = impulse.READINGS.index((-3, 3, 0))
SHIP = np.array([(a, b) for a in range(3) for b in range(3) if a != b])


def calibration(refs, rng):
    intervals = []
    measurements = []
    for rays, levels in refs:
        input_density = clock.projector((rays[:, 0] + rays[:, 1]) / np.sqrt(2))
        turned = LAW.channel(LAW.seam_kraus(clock.EDGE, math.sqrt(2)), input_density)
        books = {axis: clock.histogram(
            rng, [LAW.probability(turned, e) for e in clock.analyzers(rays[:, 0], rays[:, 1], axis)],
            RAMSEY) for axis in ("X", "Y")}
        phase = -np.array(angle_read(books, FAMILY)[::-1])
        contains(phase, levels[1])
        np.testing.assert_allclose(levels[2], 2 * levels[1], atol=TOL, rtol=0)
        intervals.append(phase)
        measurements.append({"quadratures": books, "first_gap_interval_99": phase.tolist()})
    window = float(intervals[0][0] - 2 * intervals[1][1])
    assert window > 0
    return measurements, window


def rotor_calibration(rng):
    known = {}
    rotor = None
    for polarity, readout in impulse.local_standards().items():
        full = abs(impulse.rotor_product(readout))**2
        if polarity == 1:
            rotor = full
        records = np.array([bank(rng, probabilities, TRIALS) for probabilities in full])
        for place in range(3):
            expected = np.eye(3, dtype=int)[place]
            ordered = tuple((expected - impulse.START) * 3 * polarity)
            assert records[place, impulse.READINGS.index(ordered)] == TRIALS
        known[str(polarity)] = records.tolist()
    return known, rotor[:2]


def pair_energy(refs, *, resonant):
    clear, marked = refs
    clear_levels = marked[1] if resonant else clear[1]
    local = clear[0] @ np.diag(clear_levels) @ clear[0].conj().T
    local += marked[0] @ np.diag(marked[1]) @ marked[0].conj().T
    return np.kron(local, np.eye(6)) + np.kron(np.eye(6), local)


def native_ops(arm):
    if arm != "posted_cold":
        return clock.branches()
    return [[k / np.sqrt(2) for k in LAW.pair_kraus(LAW.seam_kraus(clock.EDGE, s))]
            for s in (0., np.sqrt(2))]


def router_ops(refs):
    clear, marked = (rays for rays, _ in refs)
    generator = np.zeros((36, 36), dtype=complex)
    for parent in (1, 2):
        incoming = np.kron(marked[:, parent], clear[:, 0])
        admitted = np.sum([np.kron(clear[:, parent - daughter], marked[:, daughter])
                           for daughter in range(parent)], axis=0) / np.sqrt(parent)
        exchange = np.outer(admitted, incoming.conj())
        generator += exchange - exchange.conj().T
    return [[], [], [expm(np.pi * generator / 6)]]


def law_for(refs, ops, incoming_clear, rotor, *, resonant):
    energy = pair_energy(refs, resonant=resonant)
    sector = np.kron(LAW.SECTORS[1], np.eye(6)) + np.kron(np.eye(6), LAW.SECTORS[1])
    flat = [k for branch in ops for k in branch]
    np.testing.assert_allclose(sum(k.conj().T @ k for k in flat), np.eye(36), atol=TOL, rtol=0)
    for k in flat:
        np.testing.assert_allclose(k @ energy, energy @ k, atol=TOL, rtol=0)
        np.testing.assert_allclose(k @ sector, sector @ k, atol=TOL, rtol=0)
    clear, marked = (rays for rays, _ in refs)
    by_pair = []
    for site in PLACEMENTS:
        states = [[np.kron(m, c) if site == 0 else np.kron(c, m) for c in clear.T] for m in marked.T]
        by_pair.append(np.array(states))
    readers = np.array(by_pair)
    probabilities = np.zeros((3, len(SIGNS), 2, 3, 3))
    for parent, ray in enumerate(marked.T):
        density = np.kron(clock.projector(ray), incoming_clear)
        for sign, branch in enumerate(ops):
            if branch:
                out = LAW.channel(branch, density)
                projected = np.einsum("...i,ij,...j->...", readers.conj(), out, readers)
                np.testing.assert_allclose(projected.imag, 0, atol=TOL, rtol=0)
                probabilities[parent, sign] = projected.real
    np.testing.assert_allclose(probabilities.sum(axis=(1, 2, 3, 4)), 1, atol=TOL, rtol=0)
    return probabilities[..., None] * rotor[None, None, :, None, None, :]


def budgets(arm, admitted, rng, generator):
    if arm != "external_neutral":
        return None, admitted
    emitter_tapes = np.array([bank(rng, generator, int(n)) for n in admitted])
    selected = emitter_tapes[:, :, 1, 2].sum(axis=1)
    assert np.all(selected > 0)
    return emitter_tapes.tolist(), selected


def graph_report(tape, starts, arm):
    capture = tape[:, :, 1, :, 1:, MOVE].sum(axis=(1, 3))
    initial_level = 2 if arm == "external_neutral" else 0
    qualifying = tape[:, :, 1, :, initial_level + 1:, MOVE].sum(axis=(1, 3))
    bounds = limits(qualifying, starts[:, None])
    if arm == "resonant_router":
        exact = [[0., 0., 0.], [.25, 0., 0.], [.125, .125, 0.]]
    else:
        exact = np.zeros((3, 3))
    contains(bounds, exact)
    decisions = {}
    for a, b, c in permutations(range(3)):
        required = {(b, a), (c, a), (c, b)}
        cells = {(int(x), int(y)) for x, y in SHIP}
        rejected = any(bounds[x, y, 1] < FLOOR for x, y in required)
        rejected |= any(bounds[x, y, 0] > FLOOR for x, y in cells - required)
        accepted = all(bounds[x, y, 0] > FLOOR for x, y in required)
        accepted &= all(bounds[x, y, 1] < FLOOR for x, y in cells - required)
        decisions[f"{a}{b}{c}"] = "rejected" if rejected else "resolved" if accepted else "undetermined"
    observed = [key for key, decision in decisions.items() if decision == "resolved"]
    assert observed == (["012"] if arm == "resonant_router" else [])
    assert "undetermined" not in decisions.values()
    return {"positive_at_read": capture.tolist(), "new_positive_excess": qualifying.tolist(),
            "joint_rate_interval_99": bounds.tolist(), "permutations": decisions}


def record_arms(admitted, arms, generator, rng):
    allocation = np.array([bank(rng, np.ones(len(ARMS))/len(ARMS), int(n)) for n in admitted])
    observations = {}
    for index, arm in enumerate(ARMS):
        starts = allocation[:, index]
        emitter, eligible = budgets(arm, starts, rng, generator)
        tape = np.array([bank(rng, row, int(n)) for row, n in zip(arms[arm], eligible, strict=True)])
        np.testing.assert_array_equal(tape.sum(axis=(1, 2, 3, 4, 5)), eligible)
        np.testing.assert_array_equal(tape[:, :, 0, :, :, ZERO].sum(axis=(1, 2, 3)) +
                                      tape[:, :, 1, :, :, MOVE].sum(axis=(1, 2, 3)), eligible)
        graph = graph_report(tape, starts, arm)
        observations[arm] = {"start_by_parent": starts.tolist(), "emitter": emitter,
                             "complete_counts": tape.tolist(), "graph": graph}
    return observations


def summarize(levels):
    window = math.inf
    native = 0.
    router = 1.
    mistaken = 1.
    transfers = 0
    denominator = 0
    for stations in levels.values():
        for station in stations:
            window = min(window, station["exclusion_margin_99"])
            for row in station["held_observations"].values():
                for arm, data in row["arms"].items():
                    bounds = np.array(data["graph"]["joint_rate_interval_99"])
                    counts = np.array(data["complete_counts"])
                    assert np.array_equal(counts[:, :, 1].sum(axis=-1), counts[:, :, 1, :, :, MOVE])
                    denominators = data["start_by_parent"]
                    denominator += sum(denominators)
                    if arm == "retained_cold":
                        transfers += int(counts[:, :, 1, :, :, MOVE].sum())
                    if arm.endswith("_cold"):
                        native = max(native, float(bounds[SHIP[:, 0], SHIP[:, 1], 1].max()))
                    if arm == "resonant_router":
                        router = min(router, float(min(bounds[1, 0, 0], bounds[2, 0, 0], bounds[2, 1, 0])))
                    if arm == "external_neutral":
                        measured = np.array(data["graph"]["positive_at_read"]).sum(axis=1)
                        mistaken = min(mistaken, float(limits(measured, np.array(denominators))[:, 0].min()))
                        assert not np.array(data["graph"]["new_positive_excess"]).any()
                        assert not np.array(data["graph"]["positive_at_read"])[SHIP[:, 0], SHIP[:, 1]].any()
    return {"native_cold_gap_margin_lower_99": window, "native_graph_edge_upper_99": native,
            "smallest_supplied_router_edge_lower_99": router,
            "externally_loaded_positive_mode_and_transfer_lower_99": mistaken,
            "retained_native_balanced_transfers": transfers, "all_parent_admissions": denominator}


def run():
    archive = (HELD.HERE / "sources.json.gz").read_bytes()
    levels = json.loads(gzip.decompress(archive))["levels"]
    refs, _ = clock.references()
    (neutral, _), (charged, _) = refs
    basis = charged[3:]
    incident_ref, marked_ref = (entry[0] for entry in FACE.references()[0])
    np.testing.assert_allclose(abs(neutral.conj().T @ incident_ref), np.eye(3), atol=TOL, rtol=0)
    np.testing.assert_allclose(abs(charged.conj().T @ marked_ref), np.eye(3), atol=TOL, rtol=0)
    rotor = impulse.rotor_product(impulse.local_standards()[1])
    setups = face_setup(basis, neutral, charged, rotor)
    _, _, emitted, generator = actual_source("emitted")
    np.testing.assert_allclose(emitted, clock.projector(neutral[:, 2]), atol=TOL, rtol=0)
    cold = clock.projector(neutral[:, 0])
    records = {}
    for level, windows in levels.items():
        material = material_from_archive(windows, level)
        stations = []
        for seed in SEEDS:
            timer, impulse_rng, prep, face_rng, read = map(np.random.default_rng,
                np.random.SeedSequence([seed, int(level)]).spawn(5))
            clocks, margin = calibration(refs, timer)
            impulses, continuation_rotor = rotor_calibration(impulse_rng)
            laws = {arm: law_for(refs, router_ops(refs) if arm == "resonant_router" else native_ops(arm),
                                 emitted if arm == "external_neutral" else cold, continuation_rotor,
                                 resonant=arm == "resonant_router") for arm in ARMS}
            rows = {}
            for mode, (arrival, arrival_face) in setups.items():
                cohorts = [source.face_cohort(material, basis, arrival, helicity.MODES[mode],
                                              arrival_face, prep, face_rng) for _ in range(EXPOSURES)]
                admitted = np.sum([n for _, n in cohorts], axis=0)
                observed = record_arms(admitted, laws, generator, read)
                rows[mode] = {"held_face": [bank for bank, _ in cohorts], "arms": observed}
            stations.append({"seed": seed, "clocks": clocks, "rotor_calibration": impulses,
                             "exclusion_margin_99": margin, "held_observations": rows})
        records[level] = stations
    assert len(levels) * len(SEEDS) * (2 * 3 + 2 * 2 + len(setups) * len(ARMS) * 18) < FAMILY
    return {"donor_excerpt_sha256": sha256(archive).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "seam": clock.EDGE, "sign_axis": SIGNS, "end_port_axis": PLACEMENTS,
            "impulse_bins": impulse.READINGS, "graph_rate_floor": FLOOR,
            "family": FAMILY, "levels": records, "summary": summarize(records)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = HELD.encoded(result)
    location = HERE / "records.json.gz"
    if args.write:
        with location.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(location.read_bytes()) != data:
        raise SystemExit("Cold daughter graph records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
