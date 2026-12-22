"""Read all endpoint clock lines and the stopped material-work contributions."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..lepton_search import composed_clock as clock
from ..lepton_search import measure as held
from ..recoil_search import measure as recoil
from .... import clock_readout


SEEDS = (414373, 414397)
DRAWS = 2**32
FAMILY = 4096
TOL = 2e-12
SITES = np.asarray(clock.SITES)
SECTORS = SITES // 3
MARK = np.argmax(SECTORS, axis=1)
STARTS = np.flatnonzero((MARK == 0) & (SITES[:, 1:] == 0).all(axis=1))
BASIS_INDICES = np.ravel_multi_index(clock.COORDINATES, (6, 6, 6))


def restrict(unitary):
    return unitary[np.ix_(BASIS_INDICES, BASIS_INDICES)]


def tensor(matrices):
    return np.kron(np.kron(*matrices[:2]), matrices[2])


def booked_operations(drives):
    """Separate the SWAP signer from its conditional two-port rotation."""
    identity = np.eye(len(SITES))
    for pair, drive in zip(recoil.PAIRS, drives * 2, strict=True):
        copied = SITES.copy()
        copied[:, pair] = copied[:, pair[::-1]]
        swapped = np.array([clock.SITES.index(tuple(row)) for row in copied])
        swap = identity[swapped]
        turn = restrict(tensor([drive if site in pair else np.eye(6) for site in range(3)]))
        yield swap, (identity + swap) / 2, (identity - swap) / 2, turn


def signed_spectrum(operator):
    """Project onto eigenvalue bins, joining numerically degenerate outcomes."""
    eigenvalues, rays = np.linalg.eigh(operator)
    values, bins = np.unique(np.round(eigenvalues, 11), return_inverse=True)
    return values, bins, rays


def spectral_probabilities(waves, spectrum):
    values, bins, rays = spectrum
    born = (abs(waves @ rays.conj()) ** 2).sum(axis=2)
    return np.stack([born[..., bins == i].sum(axis=-1) for i in range(len(values))], axis=-1)


def material_lines(readers, intervals):
    """Use each calibrated port's own clear and marked ground references."""
    rays = restrict(tensor(readers))
    read_gaps = np.asarray(intervals).mean(axis=-1)
    rungs = SITES % 3
    endpoint = read_gaps[np.arange(3), SECTORS] * rungs
    total = endpoint.sum(axis=1)
    energy = (rays * total) @ rays.conj().T
    return rays, endpoint, total, energy


def word_records(rays, energy, operations, arm, admission):
    state = rays[:, STARTS].T * np.sqrt(admission[:, None])
    waves = np.repeat(state[None, :, None, :], len(recoil.KICKS), axis=0)
    phase = np.exp(1j * recoil.KICKS[:, None] * MARK)
    assert np.max(abs((phase[:, :, None] - phase[:, None, :]) * energy)) < TOL
    stops = []
    for tick, (swap, plus, minus, rotation) in enumerate(operations):
        changes = (swap @ energy @ swap - energy) / 2
        comparison = signed_spectrum(changes)
        # Independent copies stop here to read the averaged comparison effect.
        stops.append((comparison[0], spectral_probabilities(waves, comparison)))
        pos, neg = waves @ plus.T, waves @ minus.T
        turn = rotation if arm == "active" else np.eye(len(SITES))
        drive = signed_spectrum(turn.conj().T @ energy @ turn - energy)
        positive_probability = (abs(pos) ** 2).sum(axis=(2, 3))
        active_probability = spectral_probabilities(neg, drive)
        stops.append((np.r_[drive[0], 0.], np.dstack((active_probability, positive_probability))))
        # The two outcomes are interleaved by prefix for the all-sign terminal read.
        waves = np.stack((pos, neg @ turn.T), axis=3).reshape(len(recoil.KICKS), 3, -1, len(SITES))
        if tick == 0:
            waves *= phase[:, None, None, :]
    probabilities = abs(waves @ rays.conj()) ** 2
    np.testing.assert_allclose(probabilities.sum(axis=(2, 3)),
                               np.broadcast_to(admission, (len(recoil.KICKS), 3)), atol=TOL, rtol=0)
    return probabilities, stops


def sample(rng, weights):
    weights = np.asarray(weights).clip(0)
    assert abs(weights.sum() - 1) < TOL
    counts = rng.multinomial(DRAWS, weights.ravel() / weights.sum())
    assert counts.sum() == DRAWS
    return counts.reshape(weights.shape)


def mean_error(values):
    span = float(np.max(values) - np.min(values))
    return span * sqrt(log(2 * FAMILY / .01) / (2 * DRAWS))


def deposit(counts):
    return [[int(i), int(n)] for i, n in enumerate(counts.ravel()) if n]


def station(rng, drives, donor, operations):
    rays, gaps, measured = clock.phase_calibration((drives[0], drives[0], drives[1]), rng)
    # Use one family allocation for the phase and work banks in this packet.
    for row, interval in zip(measured, gaps.reshape(-1, 2), strict=True):
        lower, upper = clock_readout.angle_read(row["banks"], FAMILY)
        interval[:] = (-upper, -lower)
        row["interval_99"] = interval.tolist()
    basis, endpoint, total, energy = material_lines(rays, gaps)
    material_change = total[None, :] - total[STARTS, None]
    marked_change = endpoint[np.arange(len(SITES)), MARK][None, :] - total[STARTS, None]
    ref_gaps = np.asarray([row["gap"] for row in measured]).reshape(3, 2)
    reference_endpoint = ref_gaps[np.arange(3), SECTORS] * (SITES % 3)
    # Classify increases only when the independent local gap intervals exclude zero.
    incoming_upper = gaps[0, 1, 1] * (SITES[STARTS, 0] % 3)
    terminal_lower = gaps[MARK, 1, 0] * (SITES[np.arange(len(SITES)), MARK] % 3)
    lower_rise = terminal_lower[None, :] - incoming_upper[:, None]
    gain = (MARK == 2)[None, :] & (lower_rise > 0)
    np.testing.assert_array_less(0, material_change[gain])
    assert np.all(endpoint >= 0)
    np.testing.assert_array_less(0, marked_change[gain])
    np.testing.assert_array_less(0, (reference_endpoint.sum(axis=1)[None, :] -
                                      reference_endpoint[STARTS, 0, None])[gain])
    admission = abs(rays[0][:, 3:].conj().T @ donor) ** 2
    # The endpoint readers live in the same basis as the earlier mark-only read.
    report = {"calibrations": measured, "preparation_probabilities": admission.tolist(),
              "minimum_marked_C_rise_lower_99": float(lower_rise[gain].min()), "arms": {}}
    for arm in ("active", "parked"):
        terminal, stops = word_records(basis, energy, operations, arm, admission)
        marked = np.zeros((len(recoil.KICKS), 3, len(recoil.SIGNS), 3, 3))
        for column, site in enumerate(MARK):
            marked[..., site, SITES[column, site] % 3] += terminal[..., column]
        earlier = recoil.bank(rays, drives, arm) * admission[None, :, None, None, None]
        np.testing.assert_allclose(marked, earlier, atol=TOL, rtol=0)
        pooled = terminal.sum(axis=2)
        residual = float(np.max(abs(pooled - pooled[1])))
        assert residual < TOL
        checked = []
        for k, phase in enumerate(recoil.KICKS):
            terminal_values = material_change[:, None, :]
            exact_terminal = float(np.sum(terminal[k] * terminal_values))
            exact_stops = [float((probabilities[k] * values).sum()) for values, probabilities in stops]
            # The spectral bins group outcomes at 10⁻¹¹ radians.
            np.testing.assert_allclose(sum(exact_stops), exact_terminal, atol=5e-11, rtol=0)
            counts = sample(rng, terminal[k])
            material = float(np.sum(counts * terminal_values) / DRAWS)
            work = []
            for j, (values, probabilities) in enumerate(stops):
                raw = sample(rng, probabilities[k])
                work.append({"tick": j // 2 + 1, "read": ("comparison", "turn")[j % 2],
                             "outcomes": values.tolist(), "counts": deposit(raw),
                             "mean": float((raw * values).sum() / DRAWS),
                             "radius_99": mean_error(values)})
            terms = [sum(row["mean"] for row in work[j::2]) for j in (0, 1)]
            error = mean_error(material_change) + sum(row["radius_99"] for row in work)
            assert abs(material - sum(terms)) < error
            checked.append({"plate": float(phase), "terminal_counts": deposit(counts),
                            "positive_marked_C_fraction": float((counts * gain[:, None, :]).sum() / DRAWS),
                            "terminal_material_mean": material, "stopped_comparison_mean": terms[0],
                            "stopped_turn_mean": terms[1], "balance_residual": material - sum(terms),
                            "balance_radius_99": error, "stops": work})
        report["arms"][arm] = {"phase_erased_probability_residual": residual, "plates": checked}
    return report


def run(record, topology):
    top = held.Topology.load(topology)
    owners = top.owners
    with record.open("rb") as stream:
        archive = held.RecordArchive(stream)
        arrays = {name: archive.map_array(name) for name in archive.layouts}
        for name, array in arrays.items():
            assert sha256(memoryview(array).cast("B")).hexdigest() == archive.metadata["records_sha256"][name]
        assert top.digest() == archive.metadata["topology_digest"]
        core = np.flatnonzero(top.distance <= archive.metadata["radius"])
        assert len(core) == archive.owner_count
        assert all(owners[node] == int.from_bytes(label, "big")
                   for node, label in zip(core, arrays["owner_bytes"], strict=True))
        index = np.full(len(top.distance), -1, int)
        index[core] = np.arange(len(core))
        routes, skipped = recoil.routes(top, core, index, arrays)
        (a, port, b, back, last), settings = routes[0]
        donor = held.donor(top, index, arrays, a, port)
    drives = tuple(held.sim.rotation(*setting) for setting in settings)
    operations = list(booked_operations(drives))
    source_files = (__file__, recoil.__file__, held.__file__, clock.__file__,
                    clock_readout.__file__, held.sim.__file__, held.law.__file__)
    openwave = Path(__file__).resolve().parents[3]
    sources = {str(Path(name).relative_to(openwave.parent.parent.parent)):
               sha256(Path(name).read_bytes()).hexdigest() for name in source_files}
    out = {"record_sha256": held.digest(record), "topology_sha256": held.digest(topology),
           "source_sha256": sources,
           "eligible_routes": len(routes), "skipped": dict(skipped),
           "source_rule": "First geometry and archive admitted recoil path in archived owner order",
           "path": [[str(owners[a]), port], [str(owners[b]), back], [str(owners[b]), last]],
           "bookings": settings, "seeds": SEEDS, "shots_per_station_setting": DRAWS,
           "count_family": FAMILY, "terminal_count_axes": ["initial line", "sign word", "endpoint lines"],
           "stop_count_axes": ["initial line", "work outcome"],
           "sign_words": recoil.SIGNS, "endpoint_line_coordinates": clock.SITES,
           "labs": [station(np.random.default_rng(seed), drives, donor, operations) for seed in SEEDS]}
    plates = [plate for lab in out["labs"] for arm in lab["arms"].values() for plate in arm["plates"]]
    out["summary"] = {"matched_work_comparisons": len(plates),
                      "largest_absolute_balance_residual": max(abs(p["balance_residual"]) for p in plates),
                      "largest_balance_radius_99": max(p["balance_radius_99"] for p in plates),
                      "minimum_marked_C_rise_lower_99": min(lab["minimum_marked_C_rise_lower_99"]
                                                            for lab in out["labs"]),
                      "zero_plate": [
                          {arm: {key: data["plates"][1][key] for key in (
                              "positive_marked_C_fraction", "terminal_material_mean",
                              "stopped_comparison_mean", "stopped_turn_mean")}
                           for arm, data in lab["arms"].items()} for lab in out["labs"]]}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.records, args.topology)
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    path = Path(__file__).with_name("energy.json")
    if args.write:
        path.write_text(payload)
    elif path.read_text() != payload:
        raise SystemExit("Energy-booking records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
