"""Acquire a native signed booking and test a coherent path instrument on its recorded route.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from hashlib import sha256
from itertools import product
import json
from math import acos, cos, log, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import expm

from ..coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ..experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ..engine import native_inputs, simulate
from ..runs.replay import verify_archive


HERE = Path(__file__).resolve().parent
SHOTS = 524_288
TAPS = 384
STEP = pi / 6


def rounded(x):
    return np.asarray(x).round(8).tolist()


def selected_route(graph, rows, journal):
    """Select by native booking and journal route alone, before phase measurements."""
    held = set(map(int, np.flatnonzero((rows[:, 2] == 1) & (rows[:, 22] == 1))))
    for near in sorted(held):
        home = int(graph[near, rows[near, 23]])
        for end in np.flatnonzero(journal[home] >> 4 == 8):
            chain = [home]
            while chain[-1] != end:
                owner = chain[-1]
                word = int(journal[owner, end])
                supplier = int(graph[owner, word & 3])
                other = int(journal[supplier, end])
                if word >> 4 != 1 + (other >> 4) or word & 12 != other & 12:
                    raise ValueError("Registered route does not transfer the original sharp fact")
                chain.append(supplier)
            if chain[1] == near and chain[-2] in held and graph[chain[-2], rows[chain[-2], 23]] == end:
                return chain
    raise ValueError("No two-ended route with the specified bookings")


def native_arms(work, tables, chain, archive, identity, rng):
    seed = int(archive["seed"])
    native = NativePreparation(work, tables, level=1, seed=seed, release="20261201-coupled-v2")
    if not np.array_equal(native.untreated, archive["primary_rows"]):
        raise ValueError("Untreated sphere is different from the registered complete run")
    table = np.frombuffer(tables.read_bytes(), dtype="<f8", offset=NUMERIC_OFFSET,
                          count=PROBABILITIES).reshape(120, 157, 24, 2)
    trials = [13, 14]  # Source port 6, forward and inverse unit words with one fixed analyzer.
    blade = 2
    results = []
    for source, booked, other in [(chain[1], chain[0], chain[-1]), (chain[-2], chain[-1], chain[0])]:
        source_row = native.untreated[source]
        slot = int(source_row[23])
        back = int(native.reverse[source, slot])
        arms = [native.run({source: (-1, trial, blade, -1)}) for trial in trials]
        records = []
        for arm in arms:
            if arm[booked, 37+back] & 1 != arm[source, 32]:
                raise ValueError("Booked receiver fails to verify the signed detector outcome")
            ports, loads = native_inputs(native.graph, native.reverse, arm)
            if simulate(ports, loads)["journal_sha256"] != identity["journal_sha256"]:
                raise ValueError("Terminal modulation changed the complete sharp journal")
            records.append(int(arm[booked, 37+back]))
        if not np.array_equal(arms[0][other], arms[1][other]):
            raise ValueError("Indirect control receiver gained a material contrast")
        # Resample only the terminal detector's native 53-bit uniform, holding
        # stock, grants and terminal operations fixed across all matched copies.
        uniforms = rng.integers(0, 1 << 53, size=SHOTS)
        p = table[int(source_row[24]), trials, blade, 1]
        clicks = [int(np.count_nonzero(uniforms < np.ceil(q*(1 << 53)))) for q in p]
        measured = (clicks[0] - clicks[1]) / SHOTS
        error = sqrt(log(400) / (2*SHOTS))
        if measured <= error or abs(measured - (p[0]-p[1])) > error:
            raise ValueError("Booked source phase inversion lacks a resolved response")
        results.append({"source": source, "booked_receiver": booked, "other_endpoint": other,
                        "booked_and_other_sharp_hops": [int(archive["first_receipts"][r, source]) >> 4
                                                        for r in (booked, other)],
                        "native_source_port": 6, "native_analyzer": blade, "signed_words": trials,
                        "native_booked_copy_bytes_on_registered_draws": records,
                        "replicated_corrected_clicks_per_word": clicks, "copies_per_word": SHOTS,
                        "signed_probability_contrast_at_booked_receiver": rounded(measured),
                        "joint_99_contrast_error": rounded(error),
                        "other_endpoint_entire_material_record_identical": True,
                        "complete_sharp_journal_identical": True})
    return results


def propagate(edges, size, launches):
    """Advance localized launches using only an adjacency and the declared clock dwell."""
    h = np.eye(size) * 3
    for a, b in edges:
        h[a, b] = h[b, a] = -1
    advance = expm(-1j * STEP * h)
    stocks = np.eye(size, dtype=complex)[:, launches]
    signals = []
    for _ in range(TAPS):
        signals.append(stocks.real.copy())
        stocks = advance @ stocks
    return np.array(signals)


def detector(series, brightness, rng):
    """Balanced reference: score the two coherent source phases at one receiving endpoint."""
    signal = brightness * series
    plus = rng.binomial(SHOTS, (1 + signal) / 2)
    minus = rng.binomial(SHOTS, (1 - signal) / 2)
    score = (plus - minus) / SHOTS
    digest = sha256(np.array([plus, minus], dtype="<u4").tobytes()).hexdigest()
    return score, digest


def radius_fit(cal, train, held, error, n):
    # At an endpoint all three signed detector gains are positive in its own
    # coordinate oriented into the chain. A local reference impulse gives
    # cal[n] proportional to gain[n]^2. Absolute brightness cancels.
    if min(cal[:3]) <= error or train[0] <= error:
        raise ValueError("First three gain controls and target fundamental must resolve zero")
    gains = np.sqrt(cal[:3] / cal[0])
    ratio = train[1] / (gains[1] * train[0])
    prediction = gains[2] * train[0] * (ratio**2 - 1)
    q_corners, third_corners = [], []
    for signs in product((-1, 1), repeat=5):
        c1, c2, c3, t1, t2 = np.r_[cal[:3], train[:2]] + np.asarray(signs)*error
        k2, k3 = sqrt(c2/c1), sqrt(c3/c1)
        q_corners.append(t2/(k2*t1))
        third_corners.append(k3*(t2**2/(k2**2*t1) - t1))
    # Both target second harmonics in this experiment exclude zero; holding
    # its sign fixed makes all extrema occur on the indicated box faces.
    if abs(train[1]) <= error or not -2 < min(q_corners) <= max(q_corners) < 2:
        raise ValueError("A signed second harmonic or its radius interval is unresolved")
    distance = lambda q: (n+1)*acos(q/2)/pi - 1  # Restore the receiver's one-site wall offset.
    pred_band = [min(third_corners), max(third_corners)]
    if held < pred_band[0]-error or held > pred_band[1]+error:
        raise ValueError("Held third amplitude outside source prediction")
    return {"first_two_measured_amplitudes": rounded(train[:2]), "inferred_range_in_seam_units": rounded(distance(ratio)),
            "joint_99_range_interval": rounded([distance(max(q_corners)), distance(min(q_corners))]),
            "predicted_signed_third": rounded(prediction), "prediction_interval": rounded(pred_band),
            "held_signed_third": rounded(held)}


def path_instrument(chain, ports, rng):
    n = len(chain)
    ends, sources = [0, n-1], [1, n-2]
    launches = ends + sources
    edges = [(i, i+1) for i in range(n-1)]
    intact = propagate(edges, n, launches)
    cut = propagate([e for e in edges if e != (n//2, n//2+1)], n, launches)
    full_edges = [(i, j) for i, slots in enumerate(ports) for _, j in slots if i < j]
    mesh = propagate(full_edges, len(ports), [chain[s] for s in sources])
    frequencies = np.array([3 - 2*cos(pi*k/(n+1)) for k in range(1, n+1)])
    design = np.cos(STEP*np.arange(TAPS)[:, None]*frequencies)
    # With dwell pi/6 the paired path frequencies sum to 6; using only
    # even ticks would alias every such pair. Each subgrid retains both parities.
    training_grid = np.arange(TAPS) % 4 < 2
    held_grid = ~training_grid
    if min(np.linalg.matrix_rank(design[grid]) for grid in (training_grid, held_grid)) != n:
        raise ValueError("The disjoint time records alias the path modes")
    training_map = np.linalg.pinv(design[training_grid])
    held_map = np.linalg.pinv(design[held_grid])
    extrapolate = design[held_grid] @ training_map
    # If the underlying signed response follows these nine frequencies, each
    # held residual has error bounded by its linear weights on the independent
    # held and training detector cohorts. Cover the four traces in each of
    # two geometries and every held timestamp.
    trace_allowance = float(np.sqrt(1 + (extrapolate**2).sum(axis=1)).max()
                            * sqrt(log(2*8*sum(held_grid)/.01)/SHOTS))
    # Eighteen held/fit amplitudes across two endpoint gain controls and four source traces.
    error = max(np.linalg.norm(w, axis=1).max() for w in (training_map, held_map)) * sqrt(log(2*18/.01)/SHOTS)
    result = []
    for end_index, endpoint in enumerate(ends):
        own_trace, cal_hash = detector(intact[:, endpoint, end_index], .75, rng)
        cal = training_map @ own_trace[training_grid]
        tests = []
        for source_index, source in enumerate(sources):
            brightness = [.62, .79][source_index]
            trace, target_hash = detector(intact[:, endpoint, 2+source_index], brightness, rng)
            train = training_map @ trace[training_grid]
            third = float(held_map[2] @ trace[held_grid])
            fit = radius_fit(cal, train, third, error, n)
            truth = abs(source-endpoint)
            if not fit["joint_99_range_interval"][0] <= truth <= fit["joint_99_range_interval"][1]:
                raise ValueError("Inferred range failed the independently checked native chain length")
            mesh_trace, _ = detector(mesh[:, chain[endpoint], source_index], brightness, rng)
            mesh_prediction = design[held_grid] @ (training_map @ mesh_trace[training_grid])
            held_rms = lambda a: float(np.sqrt(np.mean(a**2)))
            path_residual = trace[held_grid] - design[held_grid] @ train
            mesh_residual = mesh_trace[held_grid] - mesh_prediction
            if max(abs(path_residual)) > trace_allowance or max(abs(mesh_residual)) <= trace_allowance:
                raise ValueError("Held time traces no longer distinguish the two aperture settings")
            fit.update({"source": chain[source], "receiver": chain[endpoint], "held_chain_hops": truth,
                        "target_counts_sha256": target_hash,
                        "isolated_path_held_trace_rms": rounded(held_rms(path_residual)),
                        "isolated_path_max_held_error": rounded(max(abs(path_residual))),
                        "held_grid_sample_ranks": [int(np.linalg.matrix_rank(design[g])) for g in (training_grid, held_grid)],
                        "all_enrolled_seams_held_trace_rms_using_same_path_modes": rounded(held_rms(mesh_residual)),
                        "all_enrolled_seams_max_held_error": rounded(max(abs(mesh_residual)))})
            if truth > 1:
                blocked = cut[:, endpoint, 2+source_index]
                if np.any(np.abs(blocked) > 1e-10):
                    raise ValueError("A disconnected seam transmits the reference amplitude")
                null, _ = detector(blocked, brightness, rng)
                fit["cut_seam_maximum_measured_absolute_click_contrast"] = rounded(max(abs(null)))
                if max(abs(null)) > sqrt(log(2*2*TAPS/.01)/SHOTS):
                    raise ValueError("Severed-path control exceeds its simultaneous null bound")
            tests.append(fit)
        result.append({"receiver": chain[endpoint], "local_calibration_counts_sha256": cal_hash,
                       "measured_gain_reference_first_three": rounded(cal[:3]), "tests": tests})
    # Select a side receiver solely from its recorded mutual contact at a path
    # site, before looking at its control detections. It remains disconnected
    # under the isolated path and is recruited when all enrolled seams open.
    side, adjacent = min((j, i) for i in chain for _, j in ports[i] if j not in chain)
    parked_signal = propagate(edges, n+1, [sources[0]])[:, n, 0]
    if np.any(abs(parked_signal) > 1e-10):
        raise ValueError("Off-route receiver on the isolated path has a coherent reading")
    side_parked, side_parked_hash = detector(parked_signal, .62, rng)
    side_open, side_open_hash = detector(mesh[:, side, 0], .62, rng)
    side_allowance = sqrt(log(2*2*TAPS/.01)/SHOTS)
    if max(abs(side_parked)) > side_allowance or max(abs(side_open)) <= side_allowance:
        raise ValueError("Off-route calibration no longer discriminates closed and open seams")
    recentered = []
    for left, right in zip(result[0]["tests"], result[1]["tests"], strict=True):
        total = left["inferred_range_in_seam_units"] + right["inferred_range_in_seam_units"]
        band = np.add(left["joint_99_range_interval"], right["joint_99_range_interval"])
        if left["source"] != right["source"] or not band[0] <= n-1 <= band[1]:
            raise ValueError("The two endpoint ranges do not close on the recorded baseline")
        recentered.append({"source": left["source"], "sum_of_inferred_endpoint_ranges": rounded(total),
                           "joint_99_sum_interval": rounded(band), "recorded_baseline_hops": n-1})
    return {"model": "Added isolated unit-exchange chain with H=3I-A, one coherent stock, signed local reference and shared pi/6 dwell. Boundary sites outside the surveyed path have zero amplitude. The native material law has no such repeated coherent forwarding or endpoint interferometer.",
            "calibration": "Path frequencies fixed before sampling. The first three gains at each endpoint come from a fresh launch at that endpoint. Training uses ticks congruent to 0 or 1 modulo 4 and the held third harmonic uses the other two phases. Both designs resolve all nine modes. Position from the Dirichlet wall is reduced by one site to give distance from the actual observer.",
            "complete_mesh_control": "Open every enrolled seam under the same added hopping operation, keeping both source and receiver fixed. The same path frequencies are fitted and tested on the same disjoint time grids.",
            "severed_control": [chain[n//2], chain[n//2+1]], "taps_per_trace": TAPS, "shots_per_sign_per_tap": SHOTS,
            "joint_99_held_trace_error_if_path_modes_apply": rounded(trace_allowance),
            "off_path_control": {"source": chain[sources[0]], "side_receiver": side,
                                 "adjacent_enrolled_chain_site": adjacent,
                                 "max_abs_signed_click_contrast_isolated_and_all_seams_open": rounded([max(abs(side_parked)), max(abs(side_open))]),
                                 "joint_99_null_allowance": rounded(side_allowance),
                                 "count_hashes": [side_parked_hash, side_open_hash]},
            "two_frame_baseline_check": recentered,
            "joint_99_amplitude_error": rounded(error), "endpoint_results": result}


def measure(tables):
    registered = archived_run_path("level1-seed2026120113.npz")
    identity = verify_archive(registered)
    if not identity["adjacent_manifest_matched"]:
        raise ValueError("Complete sphere failed its release check")
    rng = np.random.default_rng(2026120207)
    with np.load(registered) as a, TemporaryDirectory() as temp:
        ports, _ = native_inputs(a["neighbors"], a["reverse"], a["primary_rows"])
        chain = selected_route(a["neighbors"], a["primary_rows"], a["first_receipts"])
        if any(b not in dict(ports[a]).values() or a not in dict(ports[b]).values() for a,b in zip(chain, chain[1:])):
            raise ValueError("Path includes an unenrolled seam")
        native = native_arms(Path(temp), tables or build_table(Path(temp)), chain, a, identity, rng)
        instrument = path_instrument(chain, ports, rng)
    return {"schema": "reciprocal-seam-v3.native-and-added-radial-acquisition.v1",
            "level": 1, "native_observers": len(ports), "native_archive_sha256": identity["archive_sha256"],
            "native_response_table_sha256": TABLE_HASH, "native_journal_sha256": identity["journal_sha256"],
            "selected_shared_receipt_path": chain, "native_material_phase_comparisons": native,
            "added_path_experiment": instrument,
            "scope": "The unchanged bookings and journal certify phase-sensitive readout at one hop for each source and its absence at the opposite endpoint in this fixed preparation. Distance reconstruction is demonstrated only for the additional path instrument; enrolled route length is its held truth, not a physical length in a v3 continuum."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.tables)
    if args.verify:
        if result != json.loads((HERE / "radial-acquisition.json").read_text()):
            raise ValueError("Acquisition differs from the registered result")
    else:
        print(json.dumps(result, indent=2))
