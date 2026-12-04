"""Replay bounded primary formations from only present records and candidate components."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import RELEASE
from .sphere_material import local_disk
from .sphere_scale import read_inputs, reciprocal_rows
from .settled import check, digest

HERE = Path(__file__).resolve().parent


def replay(arrays, sample):
    graph, core = arrays["neighbors.u32"], arrays.get("core-mask.u8")
    frontier = sample
    owners, edges, ballots, source, service = set(), {}, {}, {}, {}
    measured = sha256()
    while frontier.size:
        a = frontier
        ids = a.tolist()
        peer, offer, own, field = reciprocal_rows(arrays, a)
        check(core is None or np.all(core[a]) and np.all(core[peer]),
              "A dependency needs a nonreporting comparison")
        n0 = own[:, 0]
        n1 = arrays["rows.u8"][peer, 0]
        check(np.all(n0 <= 2) and np.all(n1 <= 2), "Invalid initial load")
        active = offer & (n0[:, None] != 1) & (n0[:, None] + n1 == 2)
        owners.update(ids)
        decoded_ballots = np.ascontiguousarray(own[:, 14:22]).view("<u8").ravel()
        ballots.update(zip(ids, decoded_ballots.tolist(), strict=True))
        source.update(zip(ids, n0.tolist(), strict=True))
        strict = own[:, 4:7] >> 4 == 1
        observed = np.where(strict, peer, len(graph)).min(axis=1)
        check(np.all(strict.sum(axis=1) <= 1) and np.all(~strict | active),
              "Strict write incompatible with the measured opening")
        check(np.all(np.where(strict.any(axis=1), 1, n0) == own[:, 1]),
              "Terminal load cannot be attached to its observed write")
        service.update((i, p) for i, p in zip(ids, observed.tolist(), strict=True) if p < len(graph))
        for i, ps in zip(ids, (row[mask].tolist() for row, mask in zip(peer, active, strict=True)), strict=True):
            edges[i] = ps
        measured.update(a.astype("<u8", copy=False).tobytes())
        measured.update(peer.astype("<u4", copy=False).tobytes())
        measured.update(own.tobytes())
        measured.update(field.tobytes())
        frontier = np.array(sorted(set(peer[active].tolist()) - owners), dtype=np.int64)

    check(len(set(ballots.values())) == len(ballots), "Tie needs explicit priority rule")
    possible = {(i, j) for i, ps in edges.items() for j in ps if ballots[i] > ballots[j]}
    expected = {}
    for i, j in sorted(possible, key=lambda p: (ballots[p[0]], ballots[p[1]]), reverse=True):
        if i not in expected and j not in expected:
            expected.update(((i, j), (j, i)))
    check(expected == service, "Prepared active stencil does not predict the released strict writes")

    sizes = {}
    components = Counter()
    for p in owners:
        if p in sizes:
            continue
        active_component = {p}
        fringe = [p]
        while fringe:
            for q in edges[fringe.pop()]:
                if q not in active_component:
                    active_component.add(q)
                    fringe.append(q)
        components[len(active_component)] += 1
        sizes.update(dict.fromkeys(active_component, len(active_component)))

    max_dist = 0
    for p in sample.tolist():
        if sizes[p] < 2:
            continue
        d, seen, f = 0, {p}, {p}
        while f and len(seen) < sizes[p]:
            f = {q for i in f for q in edges[i]} - seen
            seen.update(f)
            d += 1
        check(len(seen) == sizes[p], "Incomplete component proof")
        max_dist = max(max_dist, d)
    sample_list = sample.tolist()
    return {
        "panel_stations": len(sample), "candidate_closure_stations": len(owners),
        "component_counts_by_size_including_inactive_singletons": dict(sorted(components.items())),
        "panel_initial_empty_single_double": [sum(source[i] == l for i in sample_list) for l in (0, 1, 2)],
        "panel_formed": sum(i in service for i in sample_list),
        "largest_candidate_component_graph_distance_from_a_panel_station": max_dist,
        "strict_partner_replay_verified_for_entire_candidate_closure": True,
        "sample_material_electric_and_recursion_sha256": measured.hexdigest(),
    }


def study(archive):
    source = json.loads((HERE / "provenance.json").read_text())
    observed = json.loads((HERE / "sphere_material.json").read_text())
    check(source["release"] == observed["release"] == RELEASE, "Unregistered study")
    payload = {}
    for name in observed["runs"]:
        man, geometry, arrays, _ = read_inputs(archive, name, source)
        prior = observed["runs"][name]
        radius = prior["main_panel_radius_in_hops"]
        ids = np.sort(local_disk(arrays["neighbors.u32"], geometry.get("center_index", 0), radius,
                                 arrays.get("core-mask.u8"))).astype(np.int64)
        row = replay(arrays, ids)
        expected = prior["main_panel"]["all_stations"]
        check(row["panel_stations"] == prior["main_panel"]["stations"] and
              row["panel_initial_empty_single_double"] == expected["initial"]["counts_0_1_2"] and
              row["panel_formed"] == sum(expected["initial"]["counts_0_1_2"][::2]) -
                                     sum(expected["terminal"]["counts_0_1_2"][::2]),
              "Different cohort from the earlier material panels")
        payload[name] = {"manifest_sha256": source["runs"][name]["manifest_sha256"],
                         "nominal_native_radius": radius, **row}
    nested = [row for title, row in payload.items() if title.startswith("level202")]
    def compare(row):
        return {k: v for k, v in row.items() if k not in
                ("manifest_sha256", "sample_material_electric_and_recursion_sha256")}
    check(all(compare(n) == compare(nested[0]) for n in nested), "Nested candidate closures differ")
    q = Fraction(225, 256) / 7
    level, radius = 202, 40
    tail = Fraction(3, 7)*(2*q)**radius
    exceptional_centres = Fraction(4*radius+2, 2**level)
    population = 20*4**level
    return {"release": RELEASE, "material_receipt_sha256": digest(HERE / "sphere_material.json"),
            "interpretation": "Finite formation depends on a verified active component, not on the total sphere. "
                 "Initial load, facing offers and priority are separate measured or prepared inputs.",
            "ideal_independent_model_only": {
                "per_owner_union_bounds_active_path_reaches_n_hops":
                    {h: float(Fraction(3, 7)*(2*q)**h) for h in (4, 6, 8, 10, 12)},
                "lower_expected_formed_share_from_isolated_active_seams_triangle_free":
                    float(3*Fraction(2, 7)*q*(1-q)**4),
                "upper_expected_formed_share_from_any_initial_candidate":
                    float(Fraction(2, 7)*(1-(1-q)**3)),
                "level202_uniform_ensemble_control": {
                    "truncation_radius": radius,
                    "root_chart_collar_fraction_bound": float(exceptional_centres),
                    "path_probability_bound": float(tail),
                    "expected_formation_fraction_difference_from_infinite_honeycomb_bound": float(exceptional_centres+tail),
                    "variance_of_full_sphere_formed_fraction_bound": float(Fraction(1+3*(2**(2*radius)-1), population)+4*tail),
                },
                "scope": "Independent reference draws for type, offers and vertex priority. Not a statistical theorem about fixed keyed seeds."},
            "runs": payload}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--output", type=Path, default=HERE / "homogeneous-repair.json")
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    measured = json.dumps(study(a.archive), indent=2)+"\n"
    if a.verify:
        check(measured == a.output.read_text(), "Replay does not match result")
    else:
        a.output.write_text(measured)
