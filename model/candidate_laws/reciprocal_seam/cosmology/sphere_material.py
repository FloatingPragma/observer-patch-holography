"""Audit observer load and flux comparisons on all released spheres and slices.

From the repository root run python -m model.candidate_laws.reciprocal_seam.cosmology.sphere_material ARCHIVE --verify.
Use --write to regenerate the receipt and figure from bounded native reads.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..thermal_history.scale.material_history import measurements
from .settled import AUDITS, CATALOGUE, check, digest, local_disk, verified_json

HERE = Path(__file__).resolve().parent


def distribution(values):
    check(len(values) and np.all(values <= 2), "Invalid load symbols")
    counts = np.bincount(values, minlength=3)
    fractions = counts / len(values)
    positive = fractions[fractions > 0]
    return {"counts_0_1_2": counts.tolist(),
            "nonunit_fraction": round(float(fractions[0]+fractions[2]), 9),
            "shannon_bits_per_load_read": round(-float(np.sum(positive*np.log2(positive))), 9)}


def bounded_panel(graph, rows, fields, core, ids):
    cohort, own, _, _, strict = measurements(ids, graph, rows, core)
    observed = rows[ids]
    initial, final = observed[:, 0], observed[:, 1]
    terminal = final[cohort]
    check(np.array_equal(initial[cohort], own[:, 0]) and
          np.array_equal(terminal, np.where(strict[:, 2], 1, own[:, 2])),
          "Recorded terminal load disagrees with the paired contact sequence")
    check(np.array_equal(observed[:, 22] == 2, final != 1) and np.all(observed[:, 47] == 1),
          "Missing clean terminal status")
    stages = [distribution(a) for a in np.column_stack((own, terminal)).T]
    changes = np.diff([s["counts_0_1_2"] for s in stages], axis=0)
    expected = np.column_stack((-(strict & (own == 0)).sum(axis=0), strict.sum(axis=0),
                                -(strict & (own == 2)).sum(axis=0)))
    check(np.array_equal(changes, expected), "Load distribution changed without paired repair")
    initial_counts = stages[0]["counts_0_1_2"]
    check(initial_counts[1] >= max(initial_counts[0], initial_counts[2]) and
          all(a["shannon_bits_per_load_read"] >= b["shannon_bits_per_load_read"] for a, b in zip(stages, stages[1:])),
          "Dominant unit-load class does not satisfy the symbol-entropy implication")
    peers = graph[ids]
    reciprocal = graph[peers] == ids[:, None, None]
    check(np.all(reciprocal.sum(axis=2) == 1), "Terminal observer missing return gateway")
    reverse = reciprocal.argmax(axis=2)
    service = observed[:, 4:7] >> 4
    enrolled = service < 2
    local_flux = fields[ids, :3].astype(int)
    peer_flux = np.take_along_axis(fields[peers, :3], reverse[:, :, None], axis=2)[:, :, 0].astype(int)
    check(np.all((peer_flux + local_flux)[enrolled] == 0) and
          np.array_equal(local_flux == -128, ~enrolled) and
          np.array_equal(peer_flux == -128, ~enrolled) and np.all(local_flux[service == 0] == 0),
          "Flux endpoints disagree or quiet service records a flux change")
    terminal_charge = fields[ids, 6].astype(int)
    check(np.array_equal(np.where(enrolled, local_flux, 0).sum(axis=1), terminal_charge-fields[ids, 5]),
          "Electric checksum does not match charge change")
    depths = observed[cohort, 8:14].copy().view("<u2")
    ordered_flux = np.take_along_axis(local_flux[cohort], depths.argsort(axis=1), axis=1)
    check(np.all((ordered_flux == 0) | strict) and np.all(np.abs(ordered_flux) <= 3),
          "Unexpected flux change in chronological contacts")
    # Join the terminal words only along enrolled sides with both peers in the
    # selected panel. This constructs a shared record comparison, not a reaction.
    terminal_peers = rows[peers, 1]
    complementary = np.abs(final.astype(int)[:, None]-terminal_peers.astype(int)) == 2
    check(not np.any(enrolled & complementary), "Directly complementary enrolled terminal seam survived")
    # Check an origin's initial word against the same word stored at its
    # first enrolled recipient, independently of when this station met it.
    sources = np.unique(np.concatenate((ids, peers.ravel())))
    source_rows = rows[sources]
    source_depth = source_rows[:, 8:14].copy().view("<u2")
    has_contact = (source_depth != 0).any(axis=1)
    first_slot = np.argmin(np.where(source_depth[has_contact] != 0, source_depth[has_contact], 65535), axis=1)
    source_with_contact = sources[has_contact]
    initial_witness = graph[source_with_contact, first_slot]
    check(np.all(initial_witness < len(graph)) and (core is None or np.all(core[initial_witness])),
          "Initial label witness not in certified coverage")
    back = graph[initial_witness] == source_with_contact[:, None]
    check(np.all(back.sum(axis=1) == 1) and
          np.array_equal((rows[initial_witness, 4+back.argmax(axis=1)] >> 2) & 3, source_rows[has_contact, 0]),
          "Initial load not corroborated by the first contact witness")
    initial_peers = rows[peers, 0]
    initial_opposite = enrolled & (np.abs(initial.astype(int)[:, None]-initial_peers.astype(int)) == 2)
    protected = (initial != 1) & ~initial_opposite.any(axis=1)
    overtaken = (final != 1) & initial_opposite.any(axis=1)
    check(np.array_equal(final != 1, protected | overtaken) and
          np.all(terminal_peers[initial_opposite & overtaken[:, None]] == 1),
          "A trapped site lost a word or an opposing peer did not retire before terminal")
    internal = enrolled & np.isin(peers, ids)
    vacant = np.sum(internal & (terminal_peers == 0), axis=1)
    double = np.sum(internal & (terminal_peers == 2), axis=1)
    bridge = (vacant > 0) & (double > 0)
    check(np.all(final[bridge] == 1), "No unit-load center between the contrasting readings")
    formed = observed[:, 2] == 2
    single = observed[:, 2] == 1
    check(np.array_equal(single | formed, final == 1) and
          np.array_equal(formed, (service == 1).any(axis=1)) and
          np.all(np.isin(terminal_charge[single], [-3, 0, 1])) and
          np.all(np.isin(terminal_charge[formed], [-3, 0])),
          "Material tag disagrees with read charge or paired repair")
    check(int(np.count_nonzero(initial == 1)+formed.sum()) == int(np.count_nonzero(final == 1)),
          "All-station initial and terminal reads disagree with strict contacts")
    witness_ids = np.unique(np.concatenate((sources, initial_witness)))
    evidence = sha256()
    for part in (ids.astype("<u4"), witness_ids.astype("<u4"), graph[witness_ids], rows[witness_ids], fields[sources]):
        evidence.update(part.tobytes())
    if core is not None:
        evidence.update(core[witness_ids].tobytes())
    return {"stations": len(ids), "cohort_stations": len(own),
            "before_contact_1_2_3_then_terminal": stages,
            "strict_endpoints_at_each_contact": strict.sum(axis=0).tolist(),
            "nonzero_flux_endpoints_at_each_contact": (ordered_flux != 0).sum(axis=0).tolist(),
            "all_stations": {"initial": distribution(initial), "terminal": distribution(final)},
            "terminal_payload_counts": {"retained_single_charge_one_third": int(np.sum(single & (terminal_charge == 1))),
                                        "retained_single_charge_minus_one": int(np.sum(single & (terminal_charge == -3))),
                                        "retained_single_charge_zero": int(np.sum(single & (terminal_charge == 0))),
                                        "formed_half_charge_minus_one": int(np.sum(formed & (terminal_charge == -3))),
                                        "formed_half_charge_zero": int(np.sum(formed & (terminal_charge == 0)))},
            "terminal_extreme_explanation": {
                "no_initial_opposite_on_enrolled_seam": int(protected.sum()),
                "all_initial_opposites_retired_through_other_repairs": int(overtaken.sum())},
            "terminal_contrast": {"enrolled_endpoints_compared": int(enrolled.sum()),
                                  "direct_complementary_enrolled_endpoints": 0,
                                  "internal_centers_with_at_least_two_enrolled_neighbors": int((internal.sum(axis=1) >= 2).sum()),
                                  "internal_centers_linking_terminal_vacant_and_double": int(bridge.sum()),
                                  "internal_two_hop_vacant_to_double_paths": int(np.sum(vacant*double))},
            "selected_material_electric_sha256": sha256(observed.tobytes()+fields[ids].tobytes()).hexdigest(),
            "bounded_evidence_by_native_order_sha256": evidence.hexdigest()}


def archive_arrays(archive, man):
    n = man["owners"]
    specs = {"neighbors.u32": ("<u4", (n, 3)), "rows.u8": ("u1", (n, 48)),
             "electric.i8": ("i1", (n, 8))}
    if not man["closure_certified"]:
        specs["core-mask.u8"] = ("u1", (n,))
    answer = {}
    for name, (dtype, shape) in specs.items():
        key = man["run"] + "/material/" + name
        pin = man["files"][key]
        path = archive / key
        check(path.stat().st_size == pin["bytes"] == np.dtype(dtype).itemsize*np.prod(shape),
              f"Invalid byte extent {key}")
        if path.stat().st_size <= 32 << 20:
            check(digest(path) == pin["sha256"], f"Array digest mismatch {key}")
        answer[name] = np.memmap(path, dtype=dtype, mode="r", shape=shape)
    return answer


def analyze(archive):
    catalogue = verified_json(archive / "catalogue.json", CATALOGUE)
    audits = verified_json(archive / "audits.json", AUDITS)
    baseline = json.loads((HERE / "settled.json").read_text())
    kernels = {key: digest(HERE.parent / "coupled" / path) for key, path in
               (("native_kernel_sha256", "coupled_run.cpp"), ("electric_kernel_sha256", "electric_run.cpp"))}
    check(catalogue["release"] == audits["release"] == baseline["release"] == RELEASE and
          all(baseline[k] == v for k, v in kernels.items()), "Archive releases or kernels differ")
    runs = {}
    for name, pin in audits["verified_manifests_sha256"].items():
        man = verified_json(archive / name / "manifest.json", pin)
        ref = baseline["runs"][name]
        check(pin == ref["manifest_sha256"] and man["release"] == RELEASE and man["run"] == name and
              all(man[k] == v for k, v in kernels.items()), "Manifest or law mismatch")
        if name in catalogue["runs"]:
            check(catalogue["runs"][name]["manifest_sha256"] == pin, "Catalogue and audit manifest mismatch")

        def bound(file):
            key = name + "/material/" + file
            return verified_json(archive / key, man["files"][key]["sha256"])

        geometry, native, electric = (bound(f) for f in ("geometry.json", "summary.json", "electric-summary.json"))
        check(native["all_core_dependencies_certified"] and
              native["seed"] == man["seed"] == electric["seed"] and electric["release"] == RELEASE and
              electric["producer_sha256"] == kernels["electric_kernel_sha256"] and
              electric["electric_sha256"] == man["files"][name+"/material/electric.i8"]["sha256"] and
              all(man["files"][name+"/material/"+k]["sha256"] == x for k, x in electric["input_sha256"].items()),
              "Electric and receiver preparations do not match")
        arrays = archive_arrays(archive, man)
        graph, rows, fields = (arrays[k] for k in ("neighbors.u32", "rows.u8", "electric.i8"))
        core = arrays.get("core-mask.u8")
        center = geometry.get("center_index", 0)
        expected = ref["material_contacts"]
        radius = expected["gateway_radius"]
        ids = local_disk(graph, center, radius, core)
        study = bounded_panel(graph, rows, fields, core, ids)
        check(study["selected_material_electric_sha256"] == expected["selected_material_electric_sha256"] and
              study["cohort_stations"] == expected["same_three_contact_owners"] and
              [sum(s["counts_0_1_2"][::2]) for s in study["before_contact_1_2_3_then_terminal"][:3]] ==
              expected["before_each_contact_nonunit_counts"] and
              study["strict_endpoints_at_each_contact"] == expected["strict_counts_by_contact"] and
              study["nonzero_flux_endpoints_at_each_contact"] == expected["nonzero_flux_counts_by_contact"],
              "Matched load sequence disagrees with settled panel")
        counts = electric["counts"]
        check(native["strict_all_owners"] == counts["strict_seams"], "Native and electric ledger totals disagree")
        result = {"native_refinement_level": geometry["level"], "manifest_sha256": pin, "seed": man["seed"],
                  "closure_certified": man["closure_certified"], "nominated_center_native_address": ref["receiver"],
                  "main_panel_radius_in_hops": radius, "main_panel": study,
                  "matched_radius12": study if radius == 12 else bounded_panel(
                      graph, rows, fields, core, local_disk(graph, center, 12, core))}
        # Native no-payload status counts terminal nonunit owners. Whole-sphere
        # initial count then follows because all strict contacts are internal.
        statuses = native["core_probe_status_counts"]
        stations = native["reported_owners"]
        check(stations == man["reporting_owners"] == sum(statuses) == electric["reported_owners"],
              "Population books cover nonmatching domains")
        final_extremes = statuses[2]
        result["reporting_terminal_status_nonunit"] = {"stations": stations, "nonunit": final_extremes,
                                                       "nonunit_fraction": round(final_extremes/stations, 9)}
        if man["closure_certified"]:
            initial_extremes = final_extremes + 2*counts["strict_seams"]
            check(initial_extremes <= stations, "Invalid inferred whole-sphere preparation census")
            if radius is None:
                check(sum(study["all_stations"]["initial"]["counts_0_1_2"][::2]) == initial_extremes and
                      sum(study["all_stations"]["terminal"]["counts_0_1_2"][::2]) == final_extremes and
                      np.sum(rows[:, 0], dtype=np.int64) == np.sum(rows[:, 1], dtype=np.int64),
                      "Whole-sphere status or net load disagrees with direct census")
            result["whole_sphere_inventory"] = {"stations": stations, "initial_nonunit": initial_extremes,
                "terminal_nonunit": final_extremes, "initial_nonunit_fraction": round(initial_extremes/stations, 9),
                "terminal_nonunit_fraction": round(final_extremes/stations, 9), "strict_repairs": counts["strict_seams"],
                "strict_repairs_with_nonzero_flux": counts["nonzero_strict_seams"]}
        runs[name] = result
    slices = [r for n, r in runs.items() if n.startswith("level202-")]
    def offset_independent(panel):
        return {k: v for k, v in panel.items() if k != "bounded_evidence_by_native_order_sha256"}

    check(len(slices) == 3 and all(
        offset_independent(s[scope]) == offset_independent(slices[0][scope])
        for s in slices[1:] for scope in ("main_panel", "matched_radius12")),
          "Level 202 runs do not share the exact central records")
    # The alternative is an independent-draw calibration, not a claim of
    # independence across deterministic address-hash streams or seeds.
    null = Fraction(2, 7) * (1 - Fraction(1, 7) * Fraction(15, 16)**2)**3
    return {"release": RELEASE, "catalogue_sha256": CATALOGUE, "audits_sha256": AUDITS, **kernels,
            "independent_draw_baseline": {"per_owner_expectation_for_no_eligible_initial_opposite":
                f"{null.numerator}/{null.denominator}", "fraction": round(float(null), 12)},
            "clock": "Ordered local accepted contacts, not synchronized time or central arrival version",
            "matched_radius12_note": "Gateway-hop radius, not a calibrated proper length or horizon",
            "nested_level202_note": "One exact repeated central panel, not three independent trials", "runs": runs}


def draw(receipt, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import ticker

    runs = receipt["runs"]
    names = [name for name in runs if name not in ("level202-r2582", "level202-r3000")]
    emphasize = {"level13", "level15-patch", "level202-r7904"}
    labels = ["L"+name.removeprefix("level").split("-")[0] + (" patch" if "patch" in name else " slice" if
              "202" in name else "") for name in names]
    colors = ["#c3a978", "#a697ce", "#7193a1", "#7aa597", "#81b6bf", "#d3b3dc", "#7dc6ff", "#e7a2c9", "#ffbe72"]
    fig, axs = plt.subplots(1, 2, figsize=(9.3, 4.4), layout="constrained")
    fig.patch.set_facecolor("#071115")
    for ax in axs:
        ax.set_facecolor("#071115")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#65848a")
        ax.tick_params(colors="#c1d3d6")
        ax.yaxis.label.set_color("#c1d3d6")
        ax.grid(axis="y", color="#29424a", linewidth=.5)
    for name, label, color in zip(names, labels, colors):
        stages = runs[name]["main_panel"]["before_contact_1_2_3_then_terminal"]
        for ax, key in zip(axs, ("nonunit_fraction", "shannon_bits_per_load_read")):
            ax.plot(range(4), [point[key] for point in stages], label=label, color=color,
                    linewidth=2.1 if name in emphasize else 1.15,
                    marker="o", markersize=3, alpha=1 if name in emphasize else .78)
    for ax in axs:
        ax.set_xticks(range(4), ["Before 1", "Before 2", "Before 3", "Terminal"])
        ax.margins(x=.09)
    axs[0].yaxis.set_major_formatter(ticker.PercentFormatter(1))
    axs[0].set_ylabel("Share reading empty or double")
    axs[1].set_ylabel("Load-symbol Shannon entropy (bits)")
    axs[0].set_title("The same observers see fewer extremes", color="#e7f5f4", loc="left", fontsize=11, pad=10)
    axs[1].set_title("Load readings become less varied", color="#e7f5f4", loc="left", fontsize=11, pad=10)
    handles, legend_labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, ncol=5, loc="outside lower center", frameon=False,
               labelcolor="#c1d3d6", fontsize=9)
    fig.savefig(output, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = analyze(args.archive)
    outfile = HERE / "sphere_material.json"
    if args.write:
        outfile.write_text(json.dumps(result, indent=2) + "\n")
        draw(result, HERE / "sphere_material.png")
    elif args.verify:
        check(json.loads(outfile.read_text()) == result, "Published material receipt differs")
        print(f"Verified {len(result['runs'])} material panels on {result['release']}.")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
