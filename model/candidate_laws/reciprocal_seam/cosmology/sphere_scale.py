"""Compare the same receiver records across the released Reciprocal Seam spheres."""

import argparse
from itertools import accumulate
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..openwave.row_28.waist_series import version_counts
from .settled import check, digest, verified_json


HERE = Path(__file__).resolve().parent
COLUMNS = [
    "version", "new_origins", "known_origins", "enrolled_crossing_seams",
    "all_wired_crossing_seams", "incoming_distinct_next_origins",
    "known_initial_nonunit", "known_settled_nonunit", "known_formed_halves",
    "known_formed_minus_e", "known_formed_neutral", "known_retained_plus_e_over_3",
    "known_initial_charge_thirds", "known_settled_charge_thirds",
    "outward_signed_boundary_charge_thirds",
]


def read_inputs(archive, name, provenance):
    pin = provenance["runs"][name]
    manifest = verified_json(archive / pin["manifest"], pin["manifest_sha256"])
    check(manifest["run"] == name and manifest["release"] == RELEASE and manifest["seed"] == pin["seed"]
          and manifest["electric_sha256"] == pin["electric_sha256"]
          and all(manifest[key] == provenance[key] for key in
                  ("native_kernel_sha256", "electric_kernel_sha256")), "Different registered preparation")

    def material_json(filename):
        rel = f"{name}/material/{filename}"
        return verified_json(archive / rel, manifest["files"][rel]["sha256"])

    geometry = material_json("geometry.json")
    electric = material_json("electric-summary.json")
    check(electric["release"] == RELEASE and electric["seed"] == manifest["seed"]
          and electric["producer_sha256"] == provenance["electric_kernel_sha256"]
          and electric["electric_sha256"] == pin["electric_sha256"]
          and all(manifest["files"][f"{name}/material/{key}"]["sha256"] == value
                  for key, value in electric["input_sha256"].items()), "Different electric acquisition")
    specs = {"neighbors.u32": ("<u4", 3), "reverse.u8": ("u1", 3), "rows.u8": ("u1", 48),
             "electric.i8": ("i1", 8)}
    if not manifest["closure_certified"]:
        specs["core-mask.u8"] = ("u1", 1)
    arrays, registered = {}, {}
    owners = manifest["owners"]
    for filename, (dtype, width) in specs.items():
        rel = f"{name}/material/{filename}"
        path = archive / rel
        reference = manifest["files"][rel]
        check(path.stat().st_size == reference["bytes"] == np.dtype(dtype).itemsize * owners * width,
              f"Inconsistent material extent for {rel}")
        if path.stat().st_size <= 32 << 20:
            check(digest(path) == reference["sha256"], f"Material digest differs for {rel}")
        arrays[filename] = np.memmap(path, mode="r", dtype=dtype, shape=(owners, width))
        registered[filename] = reference["sha256"]
    return manifest, geometry, arrays, registered


def reciprocal_rows(array_set, owners):
    graph, reverse, rows, field = (array_set[key] for key in
                                  ("neighbors.u32", "reverse.u8", "rows.u8", "electric.i8"))
    own_row = rows[owners]
    own_flux = field[owners]
    back = reverse[owners]
    peer = graph[owners]
    check(np.all(peer < len(graph)) and np.all(back < 3), "Neighbour record outside mounted graph")
    check(np.all(graph[peer, back] == owners[:, None]) and np.all(reverse[peer, back] == np.arange(3)),
          "Inconsistent facing addresses")
    slots = np.arange(3)
    offer = ((own_row[:, 7, None] >> slots) & (rows[peer, 7] >> back) & 1) != 0
    signed = own_flux[:, :3]
    peer_flux = field[peer, back]
    service = own_row[:, 4:7] >> 4
    peer_service = rows[peer, 4 + back] >> 4
    check(np.all(offer == (service < 2)) and np.all(service == peer_service)
          and np.all((signed != -128) == offer) and np.all((peer_flux != -128) == offer)
          and np.all(signed[offer].astype(int) + peer_flux[offer].astype(int) == 0)
          and np.all((own_flux[:, 6].astype(int) - own_flux[:, 5]) == np.where(offer, signed, 0).sum(axis=1)),
          "A bilateral service or electric reading differs")
    return peer, offer, own_row, own_flux


def measure_boundary(array_set, centre, budget, arrivals):
    """Discover successive rings and compare two exact ways of counting each cut."""
    frontier = np.array([centre])
    reached_ids = []
    records = []
    census = np.zeros(8, dtype=np.int64)
    cut = 0
    core_mask = array_set.get("core-mask.u8")
    for version in range(budget + 1):
        peer, offer, own_row, own_flux = reciprocal_rows(array_set, frontier)
        if core_mask is not None:
            check(np.all(core_mask[frontier] == 1) and np.all(core_mask[peer] == 1),
                  "Boundary depends on a non-reporting station")
        old = np.isin(peer, reached_ids)
        same = np.isin(peer, frontier)
        degree = int(offer.sum())
        cut += degree - 2 * int((offer & old).sum()) - int((offer & same).sum())
        reached_ids.extend(frontier.tolist())
        # A shortest path extends the enrolled ball only across its latest ring.
        forward = offer & ~(old | same)
        future = np.unique(peer[forward])
        check(cut == int(forward.sum()), "Direct and degree-based enrolled boundary counts differ")
        check(len(frontier) == (arrivals[version] if version < len(arrivals) else 0),
              "Layer does not reproduce the archived receiver arrivals")
        check(len(future) == (arrivals[version + 1] if version + 1 < len(arrivals) else 0),
              "Boundary does not expose exactly the next archived arrivals")
        # Count every wired boundary, including links barred from forwarding.
        all_peer = array_set["neighbors.u32"][reached_ids]
        total_cut = int((~np.isin(all_peer, reached_ids)).sum())
        check(total_cut >= cut, "Enrolled links must also be wired")

        kind, charge = own_row[:, 2], own_flux[:, 6]
        census += [np.count_nonzero(own_row[:, 0] != 1), np.count_nonzero(own_row[:, 1] != 1),
                   np.count_nonzero(kind == 2), np.count_nonzero((kind == 2) & (charge == -3)),
                   np.count_nonzero((kind == 2) & (charge == 0)), np.count_nonzero((kind == 1) & (charge == 1)),
                   int(own_flux[:, 5].sum()), int(charge.sum())]
        check(census[2] == census[3] + census[4] == census[0] - census[1], "Charge and formed half totals differ")
        outward = int(own_flux[:, :3][forward].sum())
        check(outward == census[7] - census[6], "Signed boundary does not recover the measured change in charge")
        records.append([version, len(frontier), len(reached_ids), cut, total_cut, len(future), *census.tolist(), outward])
        frontier = future
    return records


def replay_contact_plot(array_set, centre, previous):
    """Independently decode the matched-station counts used in the fourth panel."""
    graph, records, back, core = (array_set.get(key) for key in
                                  ("neighbors.u32", "rows.u8", "reverse.u8", "core-mask.u8"))
    radius = previous["gateway_radius"]
    if radius is None:
        panel = np.arange(len(graph))
    else:
        frontier = np.array([centre])
        panel = frontier
        for _ in range(radius):
            frontier = np.setdiff1d(graph[frontier], panel)
            panel = np.concatenate((panel, frontier))
    reached, open_slots, row, _ = reciprocal_rows(array_set, panel)
    if core is not None:
        check(np.all(core[panel] == 1) and np.all(core[reached] == 1), "Uncertified contact-panel record")
    cohort = open_slots.all(axis=1)
    record = row[cohort]
    depth = record[:, 8:14].copy().view("<u2")
    slots = back[panel[cohort]]
    other = records[reached[cohort], 4 + slots]
    before_home = record[:, 4:7]
    flipped = (other & 240) | ((other & 3) << 2) | ((other >> 2) & 3)
    check(np.array_equal(flipped, before_home), "The peer does not confirm the timed local reading")
    partners = records[reached[cohort]]
    peer_depth = partners[:, :, 8:14].copy().view("<u2")
    mirrored_depth = np.take_along_axis(peer_depth, slots[:, :, None], axis=2)[:, :, 0]
    order = np.argsort(depth, axis=1)
    ordered_depth = np.take_along_axis(depth.astype(int), order, axis=1)
    check(np.array_equal(depth, mirrored_depth) and np.all(ordered_depth[:, 0] > 0)
          and np.all(np.diff(ordered_depth, axis=1) > 0), "No unique paired contact ordering")
    words = np.take_along_axis(before_home, order, axis=1)
    own = words & 3
    after = np.where(words >> 4 == 1, 1, own)
    check(np.array_equal(own[:, 0], record[:, 0]) and np.array_equal(own[:, 1:], after[:, :-1])
          and np.array_equal(after[:, -1], record[:, 1]), "Intermediate loads do not reproduce matched terminal readings")
    check(len(panel) == previous["station_count"] and int(cohort.sum()) == previous["same_three_contact_owners"]
          and (own != 1).sum(axis=0).tolist() == previous["before_each_contact_nonunit_counts"],
          "Independent contact-panel decode does not reproduce the plotted data")


def intact_chart_control():
    """Count an independent intact honeycomb stencil and check the closed expressions."""
    def adjacent(point):
        i, j, side = point
        sign = 2 * side - 1
        return {(i, j, 1 - side), (i + sign, j, 1 - side), (i, j + sign, 1 - side)}

    seen = set()
    layer = {(0, 0, 0)}
    for r in range(33):
        seen.update(layer)
        crossing = sum(len(adjacent(point) - seen) for point in seen)
        expected = 9 * (r // 2) + (6 if r % 2 else 3)
        check(crossing == expected and len(seen) == 1 + 3 * r * (r + 1) // 2, "Honeycomb control differs")
        layer = set().union(*(adjacent(point) for point in layer)) - seen
    return {"versions_tested": [0, 32],
            "hop_ball_origins": "1+3*r*(r+1)/2",
            "crossing_seams": "9*floor(r/2)+3 for even r, +6 for odd r",
            "scope": "Ideal intact uncurved honeycomb with three ports per cell"}


def timeline(values, run):
    known = list(accumulate(values))
    total = known[-1]
    index = run["seal_version"] if run["closure_certified"] else len(values) - 1
    checkpoints = []
    for percent in (1, 10, 25, 50, 75, 90, 99, 100):
        version = int(np.searchsorted(known, (percent * total + 99) // 100))
        checkpoints.append({
            "fraction_of_last_known": percent / 100, "first_version": version, "known_origins": known[version],
            "equivalent_unit_area_disk_perimeter": 2 * sqrt(pi * known[version]),
        })
    peak = int(np.argmax(values))
    return {
        "checkpoint_reference": "Sealed component" if run["closure_certified"] else "Certified prefix",
        "last_productive_version": len(values) - 1, "seal_version": run["seal_version"],
        "endpoint_version": index, "last_known_origins": total, "last_arrivals": values[-1],
        "peak_version": peak, "peak_arrivals": values[peak],
        "coverage_checkpoints": checkpoints,
    }


def evaluate(archive):
    provenance = json.loads((HERE / "provenance.json").read_text())
    journals = json.loads((HERE / "arrivals.json").read_text())
    settled = json.loads((HERE / "settled.json").read_text())
    check(provenance["release"] == journals["release"] == settled["release"] == RELEASE,
          "Comparison inputs cite another release")
    output = {}
    for name, values in journals["runs"].items():
        previous = settled["runs"][name]
        manifest, geometry, arrays, pins = read_inputs(archive, name, provenance)
        check(previous["manifest_sha256"] == provenance["runs"][name]["manifest_sha256"]
              and previous["closure_certified"] == manifest["closure_certified"]
              and previous["journal_sha256"] == manifest["files"][manifest["journal"]]["sha256"]
              and previous["receiver"] == str(geometry.get("center", 0))
              and previous["receiver_history"]["origins"] == sum(values)
              and previous["receiver_history"]["last_productive_version"] + 1 == len(values)
              and values[0] == 1 and min(values) > 0, "Previous journal receipt differs")
        if name in ("level13", "level202-r7904"):
            independent, _ = version_counts(archive, name, provenance["runs"][name], provenance)
            check(independent == values, "Manifest version index differs from prior independent receiver tally")
        budget = min(len(values), 96) if manifest["closure_certified"] else (12 if name == "level15-patch" else 96)
        centre = geometry.get("center_index", 0)
        sample = measure_boundary(arrays, centre, budget, values)
        replay_contact_plot(arrays, centre, previous["material_contacts"])
        if manifest["closure_certified"] and len(values) <= budget:
            check(sample[-1][3] == 0, "Sealed component still has an enrolled crossing")
        output[name] = {**timeline(values, previous), "level": geometry["level"], "receiver": previous["receiver"],
                        "reporting_owners": manifest["reporting_owners"], "seed": manifest["seed"],
                        "manifest_sha256": previous["manifest_sha256"], "journal_sha256": previous["journal_sha256"],
                        "boundary_measurement_manifest_inputs": pins,
                        "matched_three_contact_panel": previous["material_contacts"],
                        "bounded_boundary_and_material": sample}
    for a, b in (("level202-r2582", "level202-r3000"), ("level202-r3000", "level202-r7904")):
        check(output[a]["bounded_boundary_and_material"] == output[b]["bounded_boundary_and_material"],
              "Nested chart does not reproduce its paired boundary readings")
    return {"release": RELEASE, "arrivals_sha256": digest(HERE / "arrivals.json"),
            "settled_sha256": digest(HERE / "settled.json"), "columns": COLUMNS,
            "conditional_perimeter": "Equal unit area per known origin and a flat disk give circumference 2*sqrt(pi*N). "
                                    "The raw crossing counts are topological records. They do not calibrate length, time or temperature.",
            "boundary_identity": "New enrolled crossings − old enclosed crossings. "
                                 "Independently check all crossings from the newest ring to the unreached neighbours.",
            "flux_identity": "Net signed outward boundary flux equals final minus initial recorded enclosed charge, in thirds. "
                             "Internal fluxes cancel under reciprocal sign agreement.",
            "intact_chart_control": intact_chart_control(), "runs": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "sphere_scale.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = evaluate(args.archive)
    if args.verify:
        check(result == json.loads(args.output.read_text()), "Replayed size comparison differs")
    else:
        args.output.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
