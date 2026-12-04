"""Compare sealed journals, certified prefixes and reciprocal material contacts on the electric release.

From the repository root run python -m model.candidate_laws.reciprocal_seam.cosmology.settled ARCHIVE
where ARCHIVE contains catalogue.json. Add --verify to compare the complete output to settled.json.
"""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..thermal_history.heat.readout import read_archive
from ..thermal_history.scale.material_history import measurements

HERE = Path(__file__).resolve().parent
CATALOGUE = "ee56043a4217bc850349d01222ff3b3aa857cf2a870c18bf35d565d9aa7c2512"
AUDITS = "819ccb00cf5b8a9ce39e99eafef7a1eff0ddf6f882c88b5547a84f2961abd71e"
PERMUTATIONS = 8191
RNG_SEED = 20261204


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def verified_json(path, expected):
    data = path.read_bytes()
    check(sha256(data).hexdigest() == expected, f"Digest mismatch at {path}")
    return json.loads(data)


def split_scan(hist):
    """Condition on bin counts and ingress, permute nonunit initial labels within each port."""
    edges = np.rint(np.linspace(0, len(hist), 9)).astype(int)
    check(np.all(np.diff(edges) > 0), "Insufficient versions for the eight-bin detector")
    groups = np.array([hist[a:b].sum(axis=0) for a, b in zip(edges, edges[1:])])
    sizes = groups.sum(axis=2)
    extremes = groups[:, :, 0] + groups[:, :, 2]
    cumulative = sizes.cumsum(axis=0)[:-1].astype(float)
    positive = sizes.sum(axis=0) > 1
    total = sizes[:, positive].sum(axis=0).astype(float)
    fraction = extremes[:, positive].sum(axis=0) / total
    expectation = cumulative[:, positive] @ fraction + (
        cumulative[:, ~positive] * extremes[:, ~positive].sum(axis=0)).sum(axis=1)
    variance = (cumulative[:, positive] * (total - cumulative[:, positive]) / (total - 1)
                * fraction * (1 - fraction)).sum(axis=1)
    valid = variance > 0
    check(np.any(valid), "No varying label across these bins")
    observed = extremes.sum(axis=1)

    def standardized(labels):
        return ((np.cumsum(labels, axis=-1)[..., :-1] - expectation)[..., valid] /
                np.sqrt(variance[valid]))

    rng = np.random.default_rng(RNG_SEED)
    simulated = np.zeros((PERMUTATIONS, 8), dtype=np.int64)
    for port in range(4):
        n = int(extremes[:, port].sum())
        if n:
            simulated += rng.multivariate_hypergeometric(sizes[:, port], n, size=PERMUTATIONS)
    reference = np.abs(standardized(simulated)).max(axis=1)

    def report(labels):
        values = standardized(labels)
        pick = np.argmax(np.abs(values))
        maximum = float(abs(values[pick]))
        return {"first_late_version": int(edges[1:-1][valid][pick]), "signed_early_z": round(float(values[pick]), 5),
                "max_scan_randomization_p": (1 + int(np.sum(reference >= maximum))) / (PERMUTATIONS + 1)}

    # Swap first-half single and second-half nonunit labels across one midpoint, within ingress.
    # The swap preserves all port and bin sizes and the null's port-specific extreme counts.
    changed = extremes.copy()
    desired = int(round(0.005 * sizes[:4].sum()))
    remaining = desired
    for port in range(4):
        for a in range(4):
            for b in range(4, 8):
                swaps = min(remaining, int(sizes[a, port] - changed[a, port]), int(changed[b, port]))
                changed[a, port] += swaps
                changed[b, port] -= swaps
                remaining -= swaps
    return {"eight_bins_first_versions": edges[:-1].tolist(), "origin_counts": sizes.sum(axis=1).tolist(),
            "nonunit_counts": observed.tolist(), "scan": report(observed),
            "positive_control": {"early_late_pairs_swapped": desired - remaining, **report(changed.sum(axis=1))}}


def nominated_history(hist):
    arrivals = hist.sum(axis=(1, 2))
    check(arrivals[0] == 1 and np.all(arrivals > 0), "Home or productive versions missing")
    bins = np.array_split(arrivals, min(16, len(arrivals)))
    return {"origins": int(arrivals.sum()), "last_productive_version": len(hist) - 1,
            "first_peak_version": int(arrivals.argmax()), "peak_arrivals": int(arrivals.max()),
            "last_arrivals": int(arrivals[-1]), "loads_0_1_2": hist.sum(axis=(0, 1)).tolist(),
            "arrivals_per_normalized_version_bin": [int(b.sum()) for b in bins],
            "split_scan": split_scan(hist)}


def small_sphere(bundle, receipt):
    all_words = bundle["first_receipts"]
    origin_loads = bundle["primary_rows"][:, 0]
    journal_sizes = []
    seals = []
    for words in all_words:
        valid = words != 65535
        check(np.array_equal((words[valid] >> 2) & 3, origin_loads[valid]), "Source and delivered loads differ")
        journal_sizes.append(int(valid.sum()))
        seals.append(int(words[valid].max() >> 4) + 1)
    check(sum(journal_sizes) == receipt["origin_memberships"] and len(seals) == receipt["terminal_seals"],
          "Membership or seal census disagrees")
    w = all_words[0][all_words[0] != 65535].astype(int)
    keys = (w >> 4) * 16 + (w & 3) * 4 + ((w >> 2) & 3)
    hist = np.bincount(keys, minlength=seals[0]*16).reshape(-1, 4, 4)
    smallest = min(journal_sizes)
    first = int(all_words[0, 0])
    check((first >> 4) == 0 and (first & 3) == 3 and hist[0].sum() == 1, "Ambiguous first register")
    return hist[:, :, :3], {"all_receivers": len(seals), "total_memberships": sum(journal_sizes),
                            "receiver0_home": {"origin": 0, "version": 0, "native_slot": first & 3,
                                               "initial_load": (first >> 2) & 3, "next_new_origins": int(hist[1].sum())},
                            "smallest_readable_component": smallest, "largest_readable_component": max(journal_sizes),
                            "owners_in_singletons": journal_sizes.count(1),
                            "seal_version_min_median_max": [min(seals), float(np.median(seals)), max(seals)]}


def local_disk(graph, center, radius, core):
    if radius is None:
        return np.arange(len(graph))
    seen = {center}
    frontier = np.array([center])
    for _ in range(radius):
        peers = np.unique(graph[frontier])
        check(peers[-1] < len(graph), "Disk left the archive")
        frontier = np.array([int(i) for i in peers if int(i) not in seen], dtype=int)
        seen.update(frontier)
    ids = np.array(sorted(seen))
    check(core is None or np.all(core[ids]), "Incomplete disk")
    return ids


def material_panel(folder, m, geometry, center, radius):
    owners = m["owners"]
    pins = {}
    arrays = {}
    specs = {"neighbors.u32": ("<u4", 3), "rows.u8": ("u1", 48), "electric.i8": ("i1", 8)}
    if not m["closure_certified"]:
        specs["core-mask.u8"] = ("u1", 1)
    for name, (dtype, width) in specs.items():
        key = m["run"] + "/material/" + name
        pin = m["files"][key]
        path = folder / name
        check(path.stat().st_size == pin["bytes"] == np.dtype(dtype).itemsize * width * owners,
              f"Wrong byte extent for {key}")
        if path.stat().st_size <= 32 << 20:
            check(digest(path) == pin["sha256"], f"Digest mismatch at {key}")
        pins[name] = pin["sha256"]
        shape = (owners,) if width == 1 else (owners, width)
        arrays[name] = np.memmap(path, dtype=dtype, mode="r", shape=shape)
    graph, rows, electric = (arrays[k] for k in ("neighbors.u32", "rows.u8", "electric.i8"))
    core = arrays.get("core-mask.u8")
    ids = local_disk(graph, center, radius, core)
    cohort, own, other, first_other, strict = measurements(ids, graph, rows, core)
    peers = graph[ids]
    back = np.argmax(graph[peers] == ids[:, None, None], axis=2)
    fields = electric[ids]
    flux = fields[:, :3].astype(int)
    peer_flux = np.take_along_axis(electric[peers, :3], back[:, :, None], axis=2)[:, :, 0].astype(int)
    service = rows[ids, 4:7] >> 4
    check(np.array_equal(flux == -128, service == 3) and np.array_equal(peer_flux == -128, flux == -128)
          and np.all((flux + peer_flux)[service < 2] == 0) and np.all(flux[service == 0] == 0),
          "Two electric observers disagree on sign, absence or zero")
    change = np.where(service < 2, flux, 0).sum(axis=1)
    check(np.array_equal(change, fields[:, 6].astype(int) - fields[:, 5]), "Local charge balance failed")
    strict_ends = int(np.count_nonzero(service == 1))
    enrolled = (service < 2)
    complementary = np.abs(rows[ids, 1].astype(int)[:, None] - rows[peers, 1].astype(int)) == 2
    check(not np.any(complementary & enrolled), "Complementary pair survived on an enrolled seam")
    depths = rows[ids[cohort], 8:14].copy().view("<u2")
    ordered_flux = np.take_along_axis(flux[cohort], depths.argsort(axis=1), axis=1)
    check(np.all((ordered_flux == 0) | strict), "Field change without strict repair")
    payload = rows[ids, 2]
    settled_charge_thirds = fields[:, 6]
    tracers = {"retained_single_plus_one_third": int(np.sum((payload == 1) & (settled_charge_thirds == 1))),
               "formed_half_minus_one": int(np.sum((payload == 2) & (settled_charge_thirds == -3))),
               "formed_half_neutral": int(np.sum((payload == 2) & (settled_charge_thirds == 0)))}
    check(tracers["formed_half_minus_one"] + tracers["formed_half_neutral"] == strict_ends,
          "Incomplete formed endpoint tracer partition")
    results = {"defect_tracer_counts": tracers, "center_native_address": str(geometry.get("center", center)), "gateway_radius": radius,
               "station_count": len(ids), "same_three_contact_owners": int(cohort.sum()),
               "before_each_contact_nonunit_counts": (own != 1).sum(axis=0).tolist(),
               "strict_counts_by_contact": strict.sum(axis=0).tolist(),
               "nonzero_flux_counts_by_contact": (ordered_flux != 0).sum(axis=0).tolist(),
               "initial_nonunit": int(np.sum(rows[ids, 0] != 1)), "settled_nonunit": int(np.sum(rows[ids, 1] != 1)),
               "strict_endpoints": strict_ends, "nonzero_flux_strict_endpoints": int(np.sum((service == 1) & (flux != 0))),
               "terminal_complementary_enrolled_endpoints": 0,
               "neighbor_comparisons_enrolled_endpoints": int(enrolled.sum()), "bulk_manifest_sha256": pins,
               "selected_material_electric_sha256": sha256(rows[ids].tobytes()+fields.tobytes()).hexdigest()}
    check(results["initial_nonunit"] - results["settled_nonunit"] == strict_ends,
          "Initial, terminal and strict contact totals disagree")
    return results


def analyze(archive):
    catalogue = verified_json(archive / "catalogue.json", CATALOGUE)
    kernels = {k: digest(HERE.parent / "coupled" / f) for k, f in
               (("native_kernel_sha256", "coupled_run.cpp"), ("electric_kernel_sha256", "electric_run.cpp"))}
    result = {"release": RELEASE, "catalogue_sha256": CATALOGUE, **kernels,
              "permutation_seed": RNG_SEED, "permutations_per_run": PERMUTATIONS, "runs": {}}
    audits = verified_json(archive / "audits.json", AUDITS)
    check(audits["release"] == RELEASE, "Survey release differs")
    result["audits_sha256"] = AUDITS
    arrivals = {"release": RELEASE, "runs": {}}
    comparable = {}
    # The signed audit register includes the radius-7904 addition to the initial ten-run catalogue.
    for name, manifest_pin in audits["verified_manifests_sha256"].items():
        if name in catalogue["runs"]:
            check(manifest_pin == catalogue["runs"][name]["manifest_sha256"], "Run registers disagree")
        m = verified_json(archive / name / "manifest.json", manifest_pin)
        check(m["release"] == catalogue["release"] == RELEASE and m["run"] == name
              and all(m[k] == v for k, v in kernels.items()), "Release or kernel mismatch")

        def load(key):
            return verified_json(archive/key, m["files"][key]["sha256"])

        receipt = load(m["receipt"])
        journal = m["files"][m["journal"]]["sha256"]
        folder = archive / name / "material"
        summary = load(f"{name}/material/summary.json")
        electric = load(f"{name}/material/electric-summary.json")
        check(electric["producer_sha256"] == kernels["electric_kernel_sha256"]
              and electric["release"] == RELEASE and electric["seed"] == m["seed"] == summary["seed"]
              and electric["electric_sha256"] == m["electric_sha256"] == m["files"][f"{name}/material/electric.i8"]["sha256"]
              and all(m["files"][f"{name}/material/{k}"]["sha256"] == v for k, v in electric["input_sha256"].items())
              and summary["all_core_dependencies_certified"] and summary["terminal_reader"].startswith("matter-only, unread electric"),
              "Electric preparation incomplete")
        geom = load(f"{name}/material/geometry.json")
        level = geom["level"]
        actual = {"manifest_sha256": manifest_pin, "receipt_sha256": m["files"][m["receipt"]]["sha256"],
                  "journal_sha256": journal, "electric_summary_sha256": m["files"][f"{name}/material/electric-summary.json"]["sha256"],
                  "seed": m["seed"], "coverage": m["journal_scope"], "closure_certified": m["closure_certified"],
                  "receiver": str(geom.get("center", 0)), "reporting_owners": m["reporting_owners"]}
        if level <= 4:
            check(digest(archive / m["journal"]) == journal, "Unverified all-observer archive")
            with np.load(archive / m["journal"], allow_pickle=False) as bundle:
                hist, actual["all_journals"] = small_sphere(bundle, receipt)
        else:
            code = {"origin_count": m["origin_count"], "last_exact_version": m["last_exact_version"],
                    "journal_file_sha256": journal}
            hist = read_archive(archive / m["journal"], code)
            if "load_counts" in receipt:
                check(hist.sum(axis=(0, 1)).tolist() == receipt["load_counts"]
                      and hist.sum(axis=(0, 2)).tolist() == receipt["ingress_counts_slots_0_1_2_self"],
                      "Receiver margin disagrees")
            if m["closure_certified"]:
                census = receipt["complete_graph_census"]
                actual["component_census"] = {"components": census["components"],
                    "singleton_owners": sum(n for s, n in census["size_multiplicities"] if s == 1),
                    "nominated_journal_fraction_of_sphere": m["origin_count"] / m["reporting_owners"]}
        arrivals["runs"][name] = hist.sum(axis=(1, 2)).tolist()
        actual["receiver_history"] = nominated_history(hist)
        actual["seal_version"] = len(hist) if m["closure_certified"] else None
        if level in (13, 202) and len(hist) >= 7905:
            actual["same_version_window_0_through_7904"] = nominated_history(hist[:7905])
        if level in (8, 10, 13):
            counts = np.asarray(actual["receiver_history"]["arrivals_per_normalized_version_bin"])
            comparable[name] = counts / counts.sum()
        radius = None if level <= 4 else (12 if level == 15 else 96)
        actual["material_contacts"] = material_panel(folder, m, geom, geom.get("center_index", 0), radius)
        if m["closure_certified"]:
            actual["whole_sphere_electric_census"] = electric["counts"]
        if name in audits["signed_detector_surveys"]:
            survey = audits["signed_detector_surveys"][name]
            summary_pin = audits["files"][survey["summary"]]["sha256"]
            detector = verified_json(archive / survey["summary"], summary_pin)
            count_pin = audits["files"][survey["counts"]]["sha256"]
            check(detector["release"] == RELEASE and detector["rows_sha256"] == survey["rows_sha256"]
                  == m["files"][name+"/material/rows.u8"]["sha256"] and detector["seed"] == m["seed"]
                  and detector["bin_sha256"] == count_pin == digest(archive / survey["counts"]),
                  "Terminal detector input or survey mismatch")
            with np.load(archive / survey["counts"], allow_pickle=False) as counts:
                axes = {axis: counts["formed_idle"][i, i].tolist() for i, axis in enumerate("XYZ")}
            check(axes == detector["formed_idle_equal_axis"], "Opposite-sign axis counts disagree")
            actual["formed_idle_matched_axes"] = {"survey_sha256": summary_pin, "counts_sha256": count_pin,
                                                  "columns": detector["formed_idle_axes"][-1], "axes": axes}
        result["runs"][name] = actual
    result["normalized_16_bin_journal_total_variation"] = {
        first + "_vs_" + second: float(np.abs(comparable[first]-comparable[second]).sum()/2)
        for first, second in (("level8", "level10"), ("level10", "level13"), ("level8", "level13"))}
    return result, arrivals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--write-arrivals", type=Path, help="Write exact new origins for every productive version")
    args = parser.parse_args()
    out, arrivals = analyze(args.archive)
    if args.verify:
        check(out == json.loads((HERE / "settled.json").read_text()), "Published receipt differs")
        check(arrivals == json.loads((HERE / "arrivals.json").read_text()), "Published arrival series differs")
        print("Verified all sphere and slice comparisons.")
    else:
        if args.write_arrivals:
            args.write_arrivals.write_text(json.dumps(arrivals, separators=(",", ":")) + "\n")
        print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
