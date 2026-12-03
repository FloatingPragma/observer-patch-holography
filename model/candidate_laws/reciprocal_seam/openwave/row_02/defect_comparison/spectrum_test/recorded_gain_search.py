"""Test charged-family readout rules on recipient-linked archives and LDC clocks."""


import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module

import numpy as np

HERE = Path(__file__).resolve().parent

GRAM = np.full((3, 3), -np.sqrt(5) / 20)
np.fill_diagonal(GRAM, 0.25)
FACTOR = np.linalg.cholesky(GRAM).T
ROLES = ("source", "receiver")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get_tags(path):
    tags = defaultdict(list)
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f):
            if row["mass_hypothesis"] == "electron_reference" and row["upper_z"] == "0":
                assert int(row["lower_z"]) > 0 and not row["measured_rest_mass_eV_over_c2"]
                tags[row["board"]].append(row)
    for rows in tags.values():
        assert len({r["component_id"] for r in rows}) == len(rows)
    return tags


def read_records(wiring, locate, rows, role):
    owner = np.array([int(r[role + "_offset"]) for r in rows])
    rec = wiring.read_station(owner)
    frame, chart_covered = locate(owner)
    complete = (rec["recorded"] & rec["covered"]).all(axis=1)
    use = complete & chart_covered
    return dict(owner=owner[use], component=np.array([int(r["component_id"]) for r in rows])[use],
                rank=rec["rank"][use].astype(int), word=rec["receipt"][use].astype(int),
                frame=frame[use], shape=np.array([r["shape"] for r in rows])[use],
                footprint_count=len(rows), complete_count=int(complete.sum()),
                chart_count=int(chart_covered.sum()))


def provenance(table, index):
    return {k: int(table[k][index]) for k in ("owner", "component", "frame")} | {
        "ranks_by_slot": table["rank"][index].tolist(), "words_by_slot": table["word"][index].tolist()}


def conflict_graph(table, include_word):
    # Integer bijection retains the full local word. Native ranks are all below 255.
    labels = table["rank"] * 256 + table["word"] if include_word else table["rank"]
    pair = {}
    neighbours = defaultdict(set)
    for index, row in enumerate(labels):
        for a, b in combinations(sorted(map(int, row)), 2):
            if a == b:
                return {"repeated_label": a, "witness": provenance(table, index)}
            pair.setdefault((a, b), index)
            neighbours[a].add(b)
            neighbours[b].add(a)
    output = {"distinct_labels": len(neighbours), "pairs": len(pair), "clique": None}
    for a in sorted(neighbours):
        for b in sorted(k for k in neighbours[a] if k > a):
            common = neighbours[a] & neighbours[b]
            for c in sorted(k for k in common if k > b):
                last = [k for k in common & neighbours[c] if k > c]
                if last:
                    clique = [a, b, c, min(last)]
                    output.update(clique=clique, edge_witnesses=[
                        {"edge": [i, j], **provenance(table, pair[i, j])} for i, j in combinations(clique, 2)])
                    return output
    return output


def monotone_conflict(table):
    pair_positions = [dict(), dict()]
    for index, ranks in enumerate(np.sort(table["rank"], axis=1)):
        for pos in range(2):
            pair_positions[pos].setdefault(tuple(map(int, ranks[pos:pos + 2])), index)
    collision = sorted(pair_positions[0].keys() & pair_positions[1].keys())
    if not collision:
        return {"pair_count": 0}
    common = collision[0]
    return {"pair_count": len(collision), "pair": list(common),
            "lower_middle": provenance(table, pair_positions[0][common]),
            "middle_upper": provenance(table, pair_positions[1][common])}


def primitives(table):
    r, w = table["rank"].astype(float), table["word"]
    own, peer = w & 3, (w >> 2) & 3
    order = np.argsort(r, axis=1)
    gaps = np.diff(np.take_along_axis(r, order, axis=1), axis=1, prepend=0)
    intervals = np.take_along_axis(gaps, order.argsort(axis=1), axis=1)
    assert np.all(intervals > 0)
    return {"rank": r, "age": 1 + r.max(axis=1, keepdims=True) - r, "interval": intervals,
            "own_plus_one": own + 1, "peer_plus_one": peer + 1,
            "load_difference_plus_one": 1 + np.abs(own - peer), "decision_plus_one": 1 + (w >> 4)}


def summary(table):
    inputs = primitives(table)
    bounds = {k: float(np.max(a.max(axis=1) / a.min(axis=1))) for k, a in inputs.items()}
    return {"lower_only_footprints": table["footprint_count"],
            "complete_reciprocal_footprints": table["complete_count"],
            "footprints_with_material_chart": table["chart_count"], "eligible": len(table["rank"]),
            "unique_eligible_stations": len(set(table["owner"])),
            "distinct_unordered_rank_triples": len(set(map(tuple, np.sort(table["rank"], axis=1)))),
            "linear_positive_gain_dynamic_range_bounds": bounds,
            "rank_only_three_colouring": conflict_graph(table, False),
            "complete_port_word_and_rank_three_colouring": conflict_graph(table, True),
            "site_scale_invariant_monotone_rank_conflict": monotone_conflict(table)}


def scoring_features(table):
    r = primitives(table)
    scores = {}
    for name in ("rank", "age", "interval"):
        for transform, val in (("linear", r[name]), ("log", np.log(r[name]))):
            ordered = np.sort(val, axis=1)
            extent = ordered[:, 2] - ordered[:, 0]
            scores[name + "_" + transform] = np.divide(
                ordered - ordered[:, :1], extent[:, None], out=np.zeros_like(ordered), where=extent[:, None] != 0)
    ordered_ranks = np.tile(np.array([0.0, 0.5, 1.0]), (len(table["rank"]), 1))
    scores["rank_order"] = ordered_ranks
    return scores


def levels(scores, slope):
    gain_roots = np.exp(0.5 * abs(slope) * (scores - 1 if slope >= 0 else -scores))
    return np.linalg.svd(FACTOR[None, :, :] * gain_roots[:, None, :],
                         compute_uv=False)[:, ::-1] ** 2


def fit_slope(scores, direction, target):
    def statistic(b):
        e = levels(scores, b * direction)
        return np.median(np.log(e[:, 1] / e[:, 0])) - target
    # A fit needs only to reproduce the observed median. Check the numerical bracket.
    lo, hi = 0.0, 32.0
    if statistic(lo) >= 0 or statistic(hi) <= 0:
        return None
    for _ in range(39):
        mid = (lo + hi) / 2
        if statistic(mid) < 0:
            lo = mid
        else:
            hi = mid
    b = direction * ((lo + hi) / 2)
    assert abs(statistic(abs(b))) < 1e-8
    return b


def disagreement(e, m, errors):
    ratios = e[:, 1:] / e[:, :1]
    expected = m[1:] / m[0]
    delta = np.abs(np.log(ratios / expected))
    low = (m[1:] - errors[1:]) / (m[0] + errors[0])
    high = (m[1:] + errors[1:]) / (m[0] - errors[0])
    return {"median_muon_abs_log_error": float(np.median(delta[:, 0])),
            "median_tau_abs_log_error": float(np.median(delta[:, 1])),
            "median_electron_normalized_levels_MeV": (m[0] * np.median(ratios, axis=0)).tolist(),
            "joint_count_within_factor_1_1": int((delta <= np.log(1.1)).all(axis=1).sum()),
            "joint_count_within_factor_1_02": int((delta <= np.log(1.02)).all(axis=1).sum()),
            "joint_count_in_quoted_ratio_enclosures": int(((ratios >= low) & (ratios <= high)).all(axis=1).sum())}


def nonlinear_search(train, held, m, errors):
    t, h = scoring_features(train), scoring_features(held)
    target = np.log(m[1] / m[0])
    models, scans = {}, []
    for name in t:
        for sign in (-1, 1):
            key = name + ("_decreasing" if sign < 0 else "_increasing")
            slope = fit_slope(t[name], sign, target)
            if slope is None:
                models[key] = {"median_muon_unattainable_within_bracket": [0, sign * 32]}
                continue
            e, f = levels(t[name], slope), levels(h[name], slope)
            unit = float(m[0] / np.median(e[:, 0]))
            train_diag, held_diag = disagreement(e, m, errors), disagreement(f, m, errors)
            mu = f[:, 1] / f[:, 0]
            tau = f[:, 2] / f[:, 0]
            scans.append(np.sort(np.log(tau[(np.abs(np.log(mu) - target) <= np.log(1.1))])))
            models[key] = {"slope": slope, "level13": train_diag, "level202": held_diag,
                           "level13_common_energy_unit_MeV": unit,
                           "level202_common_unit_median_energy_MeV": np.median(unit * f, axis=0).tolist(),
                           "level202_common_unit_all_three_within_factor_1_1":
                               int((np.abs(np.log(unit * f / m)) <= np.log(1.1)).all(axis=1).sum())}
    # Round for deterministic tie breaking of algebraically identical score maps.
    best = min((round(v["level13"]["median_muon_abs_log_error"], 8), k)
               for k, v in models.items() if "level13" in v)[1]
    ln_tol = np.log(1.1)
    def peak(targets):
        return np.max([np.searchsorted(a, targets + ln_tol, side="right") -
                       np.searchsorted(a, targets - ln_tol, side="left") for a in scans], axis=0)
    landmarks = np.linspace(np.log(2 * m[1] / m[0]), np.log(100 * m[1] / m[0]), 2001)
    true_peak = int(peak(np.array([np.log(m[2] / m[0])]))[0])
    return {"level13_muon_only_selected_model": best, "models": models,
            "target_scan": {"log_spaced_tau_over_mu_range": [2, 100], "points": len(landmarks),
                            "max_held_joint_count_over_all_models_at_PDG": true_peak,
                            "grid_points_equalling_or_beating_that_count": int((peak(landmarks) >= true_peak).sum()),
                            "scope": "Descriptive look-elsewhere sensitivity across targets and fitted laws; adjacent targets share footprints."}}


def paired_transfer(tables, source_fits, m):
    # Lock the source slope and source calibration before reading its matched recipient.
    output = {}
    target = m[1:] / m[0]
    for board, roles in tables.items():
        source, receiver = roles["source"], roles["receiver"]
        shared, i, j = np.intersect1d(source["component"], receiver["component"], return_indices=True)
        assert len(shared) and all(len(np.unique(t["component"])) == len(t["component"]) for t in roles.values())
        sf, rf = scoring_features(source), scoring_features(receiver)
        models = {}
        for key, fit in source_fits["models"].items():
            if "slope" not in fit:
                continue
            feature = key.rsplit("_", 1)[0]
            a = levels(sf[feature][i], fit["slope"])
            b = levels(rf[feature][j], fit["slope"])
            def accepted(energies, factor):
                return (np.abs(np.log(energies[:, 1:] / energies[:, :1] / target)) <= np.log(factor)).all(axis=1)
            at_source, at_receiver = accepted(a, 1.1), accepted(b, 1.1)
            jointly = at_source & at_receiver
            small = accepted(a, 1.02) & accepted(b, 1.02)
            observer_unit = fit["level13_common_energy_unit_MeV"]
            joint_absolute = ((np.abs(np.log(a * observer_unit / m)) <= np.log(1.1)).all(axis=1)
                              & (np.abs(np.log(b * observer_unit / m)) <= np.log(1.1)).all(axis=1))
            models[key] = {"source_hits_factor_1_1": int(at_source.sum()), "receiver_hits_factor_1_1": int(at_receiver.sum()),
                           "same_footprint_hits_factor_1_1": int(jointly.sum()),
                           "same_footprint_hits_factor_1_02": int(small.sum()),
                           "same_footprint_absolute_energies_factor_1_1": int(joint_absolute.sum()),
                           "joint_fraction": float(jointly.mean())}
            if key == "age_log_increasing":
                models[key]["first_three_joint_examples"] = [
                    {"component": int(shared[k]), "source": provenance(source, i[k]),
                     "receiver": provenance(receiver, j[k]),
                     "source_common_unit_MeV": (a[k] * observer_unit).tolist(),
                     "receiver_common_unit_MeV": (b[k] * observer_unit).tolist()}
                    for k in np.flatnonzero(jointly)[:3]]
                # Under uniform re-pairing inside each stratum, size N and hit counts
                # A,B give an exact expected intersection A*B/N. No independence
                # or continuous ensemble of universes is needed to compute that mean.
                group = defaultdict(lambda: [0, 0, 0])
                for shape, from_frame, to_frame, block, left, right in zip(
                        source["shape"][i], source["frame"][i], receiver["frame"][j],
                        source["owner"][i] >> 14, at_source, at_receiver):
                    counts = group[(shape, int(from_frame), int(to_frame), int(block))]
                    counts[0] += 1
                    counts[1] += int(left)
                    counts[2] += int(right)
                models[key]["joint_count_expected_after_global_repairing"] = float(at_source.sum() * at_receiver.sum() / len(shared))
                models[key]["joint_count_expected_after_matched_repairing"] = sum(a * b / n for n, a, b in group.values())
                models[key]["repaired_strata_count"] = len(group)
                models[key]["repaired_strata_fields"] = ["shape", "source_material_frame", "receiver_material_frame", "source_ancestor_at_seven_refinement_levels"]
                ranks = np.sort(source["rank"][i[at_source]], axis=1)
                separation, n = np.unique(np.diff(ranks, axis=1), axis=0, return_counts=True)
                models[key]["source_hit_adjacent_rank_gaps_and_counts"] = [
                    [int(x), int(y), int(count)] for (x, y), count in zip(separation, n)]
        output[board] = {"fully_covered_matched_footprints": len(shared), "models_trained_at_l13_source": models}
    return output


def clock_search(release, m, errors, all_tags):
    data = release.manifest("compact-frequency-gaps.json")
    by_station = defaultdict(dict)
    for line in data["runs"]:
        by_station[line["station"]][line["line"]] = line["simultaneous_99_interval"]
    target = ((m[2] - errors[2]) - (m[0] + errors[0])) / ((m[1] + errors[1]) - (m[0] - errors[0]))
    upper, eligible = [], []
    lower_ids = {int(r["source_offset"]) for r in all_tags} | {int(r["receiver_offset"]) for r in all_tags}
    for station, lines in by_station.items():
        if set(lines) != {"low–middle", "middle–high", "low–high"}:
            raise ValueError("Missing spectral line")
        whole = lines["low–high"][1]
        upper.append(whole / min(lines["low–middle"][0], lines["middle–high"][0]))
        if station in lower_ids:
            eligible.append(station)
    return {"board": "l13", "stations": len(upper), "frequency_intervals": data["clock_estimates"],
            "prepared_single_stock_port_occupation_trials": data["binary_detector_outcomes"],
            "stations_also_lower_only_source_or_receiver": sorted(eligible),
            "largest_interval_upper_bound_for_whole_to_either_adjacent_spacing": max(upper),
            "smallest_PDG_whole_to_e_mu_spacing_in_quoted_box_conservative": float(target),
            "stations_still_compatible_under_either_affine_calibration_sign": int(sum(x >= target for x in upper)),
            "scope": "Pairwise differences of three prepared modes. All offsets and either calibration sign allowed. The archive intervals are simultaneous detector bounds; no population-level particle frequencies are assumed."}


def main():
    Release = science_module("archive_campaign").Release
    Wiring = science_module("archive_campaign").Wiring
    chart_locator = science_module("catalogue_birth_coverage").chart_locator
    trial_path = HERE.parent / "mass_hypothesis_scan" / "mass-trials.csv.gz"
    target_path = HERE / "weighted-mouths.json"
    band_path = HERE / "family-band.json"
    target, band = (json.loads(p.read_bytes()) for p in (target_path, band_path))
    m, errors = np.array(list(target["target_central_values_and_quoted_errors_MeV"].values()), dtype=float).T
    assert list(target["target_central_values_and_quoted_errors_MeV"]) == ["electron", "muon", "tau"]
    w = np.array(target["weight_enclosures_over_input_windows_MeV"])
    observed = get_tags(trial_path)
    release = Release(archive_data())
    metadata = release.manifest("native-wiring/manifest.json")
    charts = release.manifest("material-ports.json")
    assert band["registered_mouths_by_slot"] == charts["material_ports_by_slot"]
    assert any(r["registered_frame_ids"] == list(range(6)) and r["representative_ports"] == [0, 2, 8]
               for r in band["all_possible_three_mouths"])
    tables = {}
    for board in ("l13", "l202"):
        wiring = Wiring(release, board, metadata)
        locate = chart_locator(board, charts)
        tables[board] = {role: read_records(wiring, locate, observed[board], role) for role in ROLES}
    out = {"construct": "Three nonnegative native mouth gains on the registered sqrt(5) band, with zero energy baseline",
           "sample": "One canonical tagged lower-Z third-station receipt per compact footprint, no upper-Z. Native strict charges/physical spin/rest mass not imposed or inferred by this screen.",
           "sha256": {p.name: digest(p) for p in (trial_path, target_path, band_path)},
           "gain_ratio_windows": {f"{i + 1}_over_{j + 1}": [w[i, 0] / w[j, 1], w[i, 1] / w[j, 0]]
                                  for i, j in ((1, 0), (2, 1), (2, 0))},
           "record_label_convention": "Enriched integer label = 256 times reciprocal rank plus local primary comparison byte. Neighbour byte explicitly checked after owner/peer exchange.",
           "catalogue": {board: {role: summary(t) for role, t in group.items()} for board, group in tables.items()},
           "nonlinear_gains": {role: nonlinear_search(tables["l13"][role], tables["l202"][role], m, errors)
                               for role in ROLES},
           "compact_mode_clock_test": clock_search(release, m, errors, observed["l13"]),
           "native_wiring_manifest_sha256": release.files["native-wiring/manifest.json"],
           "material_ports_sha256": release.files["material-ports.json"],
           "compact_clock_receipt_sha256": release.files["compact-frequency-gaps.json"]}
    out["paired_transfer"] = paired_transfer(tables, out["nonlinear_gains"]["source"], m)
    (HERE / "recorded-gain-search.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    for board, rows in out["catalogue"].items():
        for role, v in rows.items():
            print(board, role, v["eligible"], v["rank_only_three_colouring"]["clique"],
                  v["complete_port_word_and_rank_three_colouring"]["clique"],
                  v["site_scale_invariant_monotone_rank_conflict"]["pair_count"])
    for role, results in out["nonlinear_gains"].items():
        key = results["level13_muon_only_selected_model"]
        print(role, key, results["models"][key]["level202"], results["target_scan"])
    print(out["compact_mode_clock_test"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
        epilog="Set OPH_HISTORICAL_LDC_CHECKOUT to the archived collider checkout used by this comparison.")
    parser.parse_args()
    main()
