"""Reconstruct wavelength-dependent features from a receiver's distinct origin reports."""
import argparse
from collections import deque
from pathlib import Path
import json

import numpy as np
from scipy.special import j0

from model.candidate_laws.reciprocal_seam.clocks.audit import likelihood_fit, pulse_probabilities
from model.candidate_laws.reciprocal_seam.observer_tests.geometry.matched_material_disk import read_shard, verify_file


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
LIMIT = 160
WAVELENGTHS = (48, 96, 160, 224)
L13_CENTER = 1048575
# Physical chart coordinates are (u/2, sqrt(3)*v/2). Each vector has length one.
DIRECTIONS = ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1))


def reconstruct(center, graph, rows, core=None):
    """Build the equal-link chart and independently replay the enrolled first arrivals."""
    chart = {center: (0, 0, 0, 0)}
    queue = deque([center])
    enrolled = {}
    while queue:
        home = queue.popleft()
        distance, u, v, frame = chart[home]
        if core is not None and not core[home]:
            raise ValueError("Chart touches the uncertified exterior")
        if distance == LIMIT:
            continue
        links = []
        for slot, peer in enumerate(map(int, graph[home])):
            if peer >= len(graph):
                raise ValueError("Chart crosses archive boundary")
            back = graph[peer].tolist().index(home)
            direction = (frame + 2 * slot) % 6
            du, dv = DIRECTIONS[direction]
            neighbor_chart = (u + du, v + dv, (direction + 3 - 2 * back) % 6)
            if peer in chart:
                if chart[peer][1:] != neighbor_chart:
                    raise ValueError("Closed path fails to give a single Euclidean chart")
            else:
                chart[peer] = (distance + 1, *neighbor_chart)
                queue.append(peer)
            if (rows[home, 7] >> slot) & (rows[peer, 7] >> back) & 1:
                local, remote = int(rows[home, 4 + slot]), int(rows[peer, 4 + back])
                if remote != (local & 240) + ((local & 3) << 2) + ((local >> 2) & 3):
                    raise ValueError("Peers disagree on the sharp comparison")
                links.append(peer)
        enrolled[home] = links

    arrival = {center: 0}
    queue.append(center)
    while queue:
        home = queue.popleft()
        n = arrival[home]
        if n < LIMIT:
            for peer in enrolled[home]:
                if peer not in arrival:
                    arrival[peer] = n + 1
                    queue.append(peer)
    owners = np.array(sorted(arrival), dtype=int)
    versions = np.array([arrival[i] for i in owners], dtype=int)
    native_depths = rows[owners, 8:14].copy().view("<u2")
    first = np.argmin(np.where(native_depths, native_depths.astype(int), 65536), axis=1)
    readings = rows[owners, 4 + first] & 3
    if np.any(~native_depths.any(axis=1)) or not np.array_equal(readings, rows[owners, 0]):
        raise ValueError("The recorded first load disagrees with the native sharp load")
    uv = np.array([[chart[o][1], chart[o][2]] for o in owners])
    radius = np.sqrt(uv[:, 0]**2 + 3 * uv[:, 1]**2) / 2
    return len(chart), owners, versions, readings, radius


def zeroes(radius, versions, wavelength):
    counts = np.bincount(versions, minlength=LIMIT + 1)
    sums = np.bincount(versions, weights=j0(2*np.pi*radius/wavelength), minlength=LIMIT + 1)
    signal = sums / np.maximum(counts, 1)
    crossings = []
    for i in np.flatnonzero((signal[:-1] >= 0) & (signal[1:] < 0) & (counts[:-1] > 0) & (counts[1:] > 0)):
        crossings.append(round(float(i + signal[i]/(signal[i] - signal[i+1])), 6))
    return crossings


def measures(versions, readings, radius):
    # Reassign measured arrival versions within each sharp-load class, preserving
    # all shell populations, spatial source locations and load counts per version.
    reassigned = versions.copy()
    rng = np.random.Generator(np.random.PCG64(30160))
    for value in (0, 1, 2):
        selected = readings == value
        reassigned[selected] = rng.permutation(versions[selected])
    split = {}
    for label, mask in (("all", np.ones(len(readings), dtype=bool)),
                        ("vacant", readings == 0), ("double", readings == 2)):
        split[label] = {str(w): zeroes(radius[mask], versions[mask], w) for w in WAVELENGTHS}
    forecast = 2*split["all"]["160"][0] - split["all"]["96"][0]
    observed = split["all"]["224"][0]
    return {
        "origins": len(versions), "first_downward_crossings_by_load_and_wavelength": split,
        "radius_version_correlation": round(float(np.corrcoef(radius, versions)[0, 1]), 6),
        "within_load_random_reassignment_correlation": round(float(np.corrcoef(radius, reassigned)[0, 1]), 6),
        "two_scale_affine_forecast_at_224": round(forecast, 6),
        "fractional_forecast_error_at_224": round(abs(forecast/observed-1), 6),
    }


def clock_bins(rows, stock, core=None):
    """Count actual outbound cosine/sine hand reads at each registered exposure."""
    bins = np.zeros((65536, 3), dtype=np.int64)
    for start in range(0, len(rows), 250000):
        part = rows[start:start+250000]
        eligible = (part[:, 2] == stock) & (part[:, 22] == 1)
        if core is not None:
            eligible &= core[start:start+len(part)] == 1
        sample = part[eligible]
        exposure = sample[:, 40].astype(int) + 256*sample[:, 41].astype(int)
        bins[:, 0] += np.bincount(exposure, minlength=len(bins))
        for axis in (0, 1):
            clicked = (sample[:, 33] >> axis) & 1
            bins[:, axis+1] += np.bincount(exposure[clicked == 1], minlength=len(bins))
    t = np.flatnonzero(bins[:, 0])
    return t, bins[t, 0], bins[t, 1:]


def clock_transfer(calibration, target):
    t, n, hits = calibration
    frequency = likelihood_fit(t, n, hits)
    t, n, hits = target
    probabilities = pulse_probabilities(t, frequency)
    constant = hits.sum(axis=0) / n.sum()
    def log_score(p):
        return float(np.sum(hits*np.log(p) + (n[:, None] - hits)*np.log1p(-p)))
    tolerance = np.sqrt(np.log(4*len(n)/0.01)/(2*n))
    return {"fit_on_level202_held_reference_bookings": int(calibration[1].sum()),
            "fit_frequency_per_native_exposure": round(float(frequency), 6),
            "level13_formed_pair_bookings_in_shard_zero": int(n.sum()),
            "level13_distinct_outbound_exposures": len(t),
            "level13_quadratures_outside_simultaneous_99pct_count_allowance": int(np.sum(np.abs(hits/n[:,None]-probabilities) > tolerance[:,None])),
            "level13_log_score_gain_over_separately_fitted_flat_quadratures": round(log_score(probabilities)-log_score(constant), 4)}


def measure_level202(folder):
    where = RUNS / "level202-r3000"
    receipt = json.loads((where / "level202-central.json").read_text())
    n = receipt["buffered_owners"]
    filenames = ("neighbors.u32", "rows.u8", "core-mask.u8", "keys.u64", "geometry.json")
    for name in filenames:
        verify_file(folder/name, receipt["inputs_sha256"][name])
    journal = where / receipt["journal"]
    verify_file(journal, receipt["journal_file_sha256"])
    center = json.loads((folder / "geometry.json").read_text())["center_index"]
    graph = np.memmap(folder/"neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    rows = np.memmap(folder/"rows.u8", mode="r", dtype="u1", shape=(n, 48))
    core = np.memmap(folder/"core-mask.u8", mode="r", dtype="u1", shape=(n,))
    keys = np.memmap(folder/"keys.u64", mode="r", dtype="<u8", shape=(n,))
    size, owners, versions, readings, radius = reconstruct(center, graph, rows, core)
    with np.load(journal, allow_pickle=False) as archive:
        offsets = np.cumsum(archive["offset_delta"], dtype="<u8")
        arrivals = np.cumsum(archive["version_delta"], dtype="<i4")
        selected = arrivals <= LIMIT
        if not (np.array_equal(keys[owners], offsets[selected]) and
                np.array_equal(versions, arrivals[selected]) and
                np.array_equal(readings, archive["port_and_load"][selected] & 3)):
            raise ValueError("Compiled origin, load or arrival disagrees with the recorded central journal")
    return {"seed": receipt["base_seed"], "receiver": receipt["observer_native_address"],
            "exact_chart_sites": size, "journal_sha256": receipt["journal_file_sha256"],
            **measures(versions, readings, radius)}, clock_bins(rows, 1, core)


def measure_level13(folder, identity_path):
    identity = json.loads(identity_path.read_text())
    verify_file(folder/"manifest.json", identity["archived_manifest_sha256"])
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20*4**13:
        raise ValueError("Missing full v3 material identity")
    manifest = json.loads((folder/"manifest.json").read_text())
    entry = manifest["shards"][0]
    graph, rows = read_shard(folder / entry["path"], entry)
    size, owners, versions, readings, radius = reconstruct(L13_CENTER, graph, rows)
    return {"seed": identity["seed"], "receiver": L13_CENTER, "exact_chart_sites": size,
            "material_shard_sha256": entry["sha256"], **measures(versions, readings, radius)}, clock_bins(rows, 2)


def run(large, small, identity):
    a, calibration = measure_level202(large)
    b, target = measure_level13(small, identity)
    observed13 = b["first_downward_crossings_by_load_and_wavelength"]["all"]["224"][0]
    return {"law": "Reciprocal Seam v3", "last_local_version": LIMIT,
            "spatial_units": "Equal seam length in the receivers' planar chart",
            "time_units": "Local journal comparisons", "level202": a, "level13": b,
            "clock_control": clock_transfer(calibration, target),
            "level202_forecast_minus_level13_observed_at_224": round(a["two_scale_affine_forecast_at_224"] - observed13, 6)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level202_material", type=Path)
    parser.add_argument("level13_release", type=Path)
    parser.add_argument("--identity", type=Path, default=RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.level202_material, args.level13_release, args.identity)
    if args.verify:
        if result != json.loads((HERE/"results.json").read_text()):
            raise ValueError("The reconstruction differs from the receipt")
    else:
        print(json.dumps(result, indent=2))
