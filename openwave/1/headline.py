"""Recompute the OpenWave row 1 headline from the receipts in data/.

Run from the repository root:  python3 -I -B openwave/1/headline.py

Standard library only. Nothing is imported from the research code. Every check
raises ValueError on a mismatch, so a failed gate exits with status 1. The
script ends with negative controls: changed copies of two receipts that the
same checks must reject.

Where a value can only be read back from a stored summary, the check says so.
The receipt enclosing-stations.json stores the joint rim readings and their
weights, not the individual seam words behind them.
"""

from collections import Counter
import copy
from fractions import Fraction
import json
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
F = Fraction
HALF = F(1, 2)


def read(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def moments(law):
    """Means, squares and cross moment of a joint law {(x, y): p}."""
    require(sum(law.values()) == 1, "Joint outcome weights do not sum to one")
    return {
        "mean": [sum(p * x for (x, _), p in law.items()), sum(p * y for (_, y), p in law.items())],
        "square": [sum(p * x * x for (x, _), p in law.items()), sum(p * y * y for (_, y), p in law.items())],
        "cross": sum(p * x * y for (x, y), p in law.items()),
    }


def text(m):
    return {"mean": [str(v) for v in m["mean"]], "square": [str(v) for v in m["square"]],
            "cross": str(m["cross"])}


# 1. Disjoint rim stations on the two Level 202 releases (scorecard measurement).

CAMERA_SHA256 = "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020"
STATED_RIMS = {49: 9, 5: 7}


def enclosing_stations(data):
    require(data["camera_sha256"] == CAMERA_SHA256, "Different Level 202 camera")
    require([p["rank"] for p in data["panels"]] == [49, 5], "Expected the rank-49 and rank-5 releases")
    out = {}
    for panel in data["panels"]:
        rank = panel["rank"]
        birth, route = panel["birth"], panel["booked_route"]
        stations = panel["joint_reporting_stations"]
        require(route[0] == birth[0] and birth[1] not in route and len(set(route)) == len(route),
                f"rank {rank}: booked route does not start at the birth owner")
        require(route[-1] in panel["distant_region"], f"rank {rank}: route does not end in the distant region")
        require(not set(stations["birth"]) & set(stations["stop"]),
                f"rank {rank}: the two receivers share a reporting station")
        require(not set(panel["compensators"]) & (set(panel["distant_region"]) | set(birth)),
                f"rank {rank}: a colour reference sits inside a read region")
        require(panel["waits"] == [0, 1, 3], f"rank {rank}: different free face updates")

        # Rim count and the error-correcting distance of the disjoint rims.
        d = len(panel["enrolled_seams_per_rim"])
        require(d == STATED_RIMS[rank], f"rank {rank}: {d} disjoint rims, stated {STATED_RIMS[rank]}")
        k = (d - 1) // 2
        certificate = {"minimum_distinct_seam_reports": d, "arbitrary_errors_corrected": k,
                       "erasures_corrected_alone": d - 1, "ambiguous_errors_each": k,
                       "ambiguous_erasures": d - 2 * k}
        require(panel["distance_certificate_at_stop"] == certificate,
                f"rank {rank}: stored distance certificate differs from the rim count")

        # Native joint law of the two disjoint receivers (read back from the stored summary).
        native = Counter()
        for near, far, weight in panel["joint_readings_and_weights_e"]:
            require(type(near) is int and type(far) is int, f"rank {rank}: a receiver reading is not whole")
            require(near * far == 0 and near + far == -1,
                    f"rank {rank}: both receivers hold part of the unit")
            native[(F(near), F(far))] += F(weight)
        m_native = moments(native)
        require(m_native == {"mean": [-HALF, -HALF], "square": [HALF, HALF], "cross": 0},
                f"rank {rank}: native receiver moments differ from the stated values")

        # Changed booking: half the native exchange current on the same charged branch.
        half = {tuple(F(x) for x in panel["changed_booking_current_e"]): F(1)}
        m_half = moments(half)
        require(m_half == {"mean": [-HALF, -HALF], "square": [F(1, 4), F(1, 4)], "cross": F(1, 4)},
                f"rank {rank}: half-current control moments differ")
        residual = [F(x) for x in panel["changed_booking_flux_minus_material_e"]]
        require(residual == [-HALF, HALF], f"rank {rank}: changed booking must leave opposite Gauss residuals")
        require(m_native["mean"] == m_half["mean"] and m_native["cross"] != m_half["cross"],
                f"rank {rank}: the joint reading must separate equal means")
        out[f"rank_{rank}"] = {
            "disjoint_rims": d, "rim_seams_total": sum(panel["enrolled_seams_per_rim"]),
            "faults_corrected": f"{k} wrong reports or {d - 1} erasures",
            "native_joint_law_e": {f"({x}, {y})": str(p) for (x, y), p in sorted(native.items())},
            "native_moments": text(m_native),
            "half_current_moments": text(m_half),
            "half_current_gauss_residual_e": [str(x) for x in residual],
        }
    return out


# 2. Changed-law control: seam gain g on the complete Level 1 sphere, same readers.

STATED_GAIN_LAWS = {
    "1": {("-1", "0"): HALF, ("0", "-1"): HALF},
    "1/2": {("-1", "0"): HALF, ("-1/2", "-1/2"): HALF},
    "0": {("-1", "0"): F(1)},
    "2": {("-1", "0"): HALF, ("1", "-2"): HALF},
}


def gain_sweep(data):
    sphere = data["level1_sphere"]
    require(data["release"] == "20261203-electric-seams-v1" and data["seed"] == 2026120113,
            "Different Level 1 release")
    require(data["level1_manifest_sha256"] == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
            "Different Level 1 manifest")
    require(sphere["strict_births_from_archive"] == [[1, 3], [10, 11], [25, 66]], "Different strict births")
    require(len(sphere["births"]) == 3, "Expected all three strict births")
    summary = {}
    for birth in sphere["births"]:
        require([g["gain"] for g in birth["gains"]] == ["1", "1/2", "0", "2"], "Different gain set")
        for gain in birth["gains"]:
            g = gain["gain"]
            law, mismatched, residual_owners = Counter(), 0, set()
            for term in gain["terms"]:
                receivers = term["receivers_after_route"]
                pair = (receivers["near_birth_region"]["cut"], receivers["far_stop"]["cut"])
                law[pair] += F(term["probability"])
                mismatched += any(F(r["cut"]) != F(r["enclosed"]) for r in receivers.values())
                residuals = term["gauss_residuals_after_route_e"]
                require(all(F(value) != 0 for value in residuals.values()), "Zero value listed as a residual")
                require(sum(F(value) for value in residuals.values()) == 0, "Residuals must cancel in total")
                # Every branch of a changed gain leaves some owner unbalanced; gain one leaves none.
                require(bool(residuals) == (g != "1"),
                        f"birth {birth['birth']}, gain {g}: a branch has the wrong Gauss balance")
                residual_owners.update(residuals)
            require(dict(law) == STATED_GAIN_LAWS[g], f"birth {birth['birth']}, gain {g}: receiver law differs")
            if g == "1":
                require(mismatched == 0 and not residual_owners,
                        "Gain one must keep every cut equal to its enclosed charge")
            else:
                require(mismatched > 0 and residual_owners,
                        f"gain {g}: a changed gain must break some owner's Gauss comparison")
            sharp_halves = law.get(("-1/2", "-1/2"), 0)
            require((sharp_halves > 0) == (g == "1/2"), f"gain {g}: unexpected sharp half pair")
            entry = summary.setdefault(g, {"receiver_law_e": {f"({a}, {b})": str(p) for (a, b), p in law.items()},
                                           "terms_with_cut_not_equal_enclosed": 0})
            require(entry["receiver_law_e"] == {f"({a}, {b})": str(p) for (a, b), p in law.items()},
                    "Births disagree at equal gain")
            entry["terms_with_cut_not_equal_enclosed"] += mismatched
    archived = data["archived_level1_booked_exchanges"]
    require(archived["booked_exchange_endpoints"] == 28 and archived["nonzero_endpoints"] == 22
            and archived["distinct_out_over_entering"] == ["1"], "Different archived booked exchanges")
    summary["archived_release_booked_exchange_ratio"] = "1 on 22 of 28 endpoints (producer writes gain one)"
    return summary


# 3. The charge table decides whole against halves (topology closeout countermodels).

def table_alternatives(data):
    models = data["closed_cut_countermodels"]
    stated = {
        "native_declared_calibration": ({("-1", "0"): HALF, ("0", "-1"): HALF}, F(-1), F(0)),
        "pure_Y_true_half_split_comparison": ({("-1/2", "-1/2"): F(1)}, F(-1), F(1, 4)),
        "per_load_offset_comparison": ({("-1/2", "1/2"): HALF, ("1/2", "-1/2"): HALF}, F(0), F(-1, 4)),
    }
    out = {}
    collars = set()
    for name, (law_expected, total, cross) in stated.items():
        model = models[name]
        law = Counter()
        for result in model["results"]:
            a, b = result["cuts_e"]
            require(F(a) + F(b) == total, f"{name}: cuts do not add to the enclosed total")
            law[(a, b)] += F(result["probability"])
        require(dict(law) == law_expected, f"{name}: cut law differs")
        m = moments({(F(a), F(b)): p for (a, b), p in law.items()})
        require(m["cross"] == cross, f"{name}: cross moment differs")
        collars.add(json.dumps(model["collar_both_arms_conditional"], sort_keys=True))
        out[name] = {"cut_law_e": {f"({a}, {b})": str(p) for (a, b), p in law.items()}, "cross": str(m["cross"])}
    require(len(collars) == 1, "The collar record must be the same under all three tables")
    census = data["compiled_census"]
    seen = census["load_shift_changed_transfers_at_one_incident_word"]
    require(census["ordered_columns"] == 147 and census["exact_readings_compared"] == 3 * seen["seen"] == 459
            and (seen["repair"], seen["exchange"]) == (8, 22), "Different compiled census")
    out["collar_record_identical_under_all_tables"] = True
    out["census"] = "459 exact readings; a load offset changes 8 repair and 22 exchange transfers of 153"
    return out


# 4. Spatial periods: unit generator on the release, a third on the colour control.

def spatial_periods(data):
    require(data["calibration"] == "three outward seam thirds per positive turn" and data["free_ticks"] == [0, 1, 3],
            "Different period calibration")
    out = {}
    for name in ("rank49", "rank5"):
        panel = data[name]
        cycles = panel["camera_counts"]["independent_cycles"]
        require(cycles == 590, f"{name}: independent cycle count differs")
        require(panel["blank"]["basis"]["basis_period_counts_e"] == {"0": cycles}, f"{name}: blank period nonzero")
        require(sum(F(h["amplitude"]) ** 2 for h in panel["heralds"]) == 1, f"{name}: herald weights incomplete")
        for branch in panel["branches"]:
            for record in branch["records"].values():
                counts = record["basis"]["basis_period_counts_e"]
                require(sum(counts.values()) == cycles, f"{name}: period basis incomplete")
                require(all(F(v).denominator == 1 for v in counts), f"{name}: a fractional release period")
        out[name] = {"independent_cycles": cycles, "release_periods": "whole units only"}
    colour = data["observable_native_colour"]
    whole = colour["whole_camera"]
    require(whole["period_group_generator_e"] == "1/3" and sum(whole["basis_period_counts_e"].values()) == 590,
            "Colour control: the camera must resolve a third")
    require(colour["enclosures_e"] == {"colour": "1/3", "charged": "-1"}, "Colour control enclosures differ")
    local = colour["local_camera"]
    require(local["period_group_generator_e"] == "1"
            and sum(local["basis_period_counts_e"].values()) == colour["local_independent_cycles"] == 12,
            "Colour control: the neighbourhood of the unit must keep generator one")
    out["colour_control"] = {"whole_camera_generator_e": "1/3", "colour_enclosure_e": "1/3",
                             "local_generator_e": "1"}
    return out


# 5. Catalogue rank-1 booking: raw signed seam records on four cuts.

def signed_sums(cuts, regions, chart):
    require(len(cuts) == len(regions), "Missing boundary record")
    sums = []
    for cut, region in zip(cuts, regions, strict=True):
        records = cut["outward_and_reversed_thirds"]
        pairs = [(source, peer) for source, peer, _, _ in records]
        expected = {(source, peer) for source in region for peer in chart[str(source)]["neighbours"]
                    if peer not in region}
        require(len(pairs) == len(set(pairs)) and set(pairs) == expected, "Incomplete or repeated cut seam")
        total = F(0)
        for _, _, outward, reversed_copy in records:
            flux = F(outward)
            require(flux == -F(reversed_copy), "Reciprocal readings disagree")
            total += flux
        require(total == F(cut["cut_charge_thirds"]), "Incorrect deposited cut sum")
        sums.append(total)
    return sums


def lepton_booking(lepton):
    regions = lepton["enclosures"]
    chart = lepton["archive"]["recorded_chart"]
    require(len(regions) == 4, "Expected two cuts at each end")
    source, partner, receiver = lepton["archive"]["owners"]
    require(regions[0] == [source] and regions[2] == [receiver], "Mismatched booking")
    require(set(regions[0]) < set(regions[1]) and set(regions[2]) < set(regions[3]), "Cuts must be nested")
    require(set(regions[1]).isdisjoint(regions[3]), "Source and receiver overlap")
    require(all(partner not in region for region in regions), "Cut includes the held partner")
    stops = {"after_formation": [-3, -3, 0, 0], "after_delivery": [0, 0, -3, -3],
             "after_completed_quiet_contacts": [0, 0, -3, -3]}
    require(set(lepton["outcomes"]) == {"lower", "upper"}, "Missing herald")
    readings = {}
    for herald, receipt in lepton["outcomes"].items():
        readings[herald] = {}
        require(F(receipt["exact_formation_weight"]) == HALF, "Wrong herald weight")
        for stop, expected in stops.items():
            if herald == "upper":
                expected = [0, 0, 0, 0]
            observed = signed_sums(receipt[stop], regions, chart)
            require(observed == expected, f"{herald} herald differs at {stop}")
            readings[herald][stop] = [int(value) for value in observed]
    half = signed_sums(lepton["separately_prepared_half_flux_meter_control"], regions, chart)
    require(half == [F(-3, 2)] * 4, "Half-flux control was not resolved")
    return {"unit": "e/3", "lower_herald_cut_sums": readings["lower"], "upper_herald_cut_sums": readings["upper"],
            "prepared_half_cut_sums": [str(reading) for reading in half]}


# 6. Completed primary transport, the changed four-site interaction and the paired-herald audit.

def transport_controls(primary, control, sector):
    require(primary["ordered_inputs"] == 49 and primary["quiet_inputs"] == 47, "Incomplete primary input table")
    require(primary["native_primary"]["endpoint_changes_in_thirds"] == [-3, 0, 3], "Unexpected charge transfer")
    require(not primary["native_primary"]["fractional_transfer_inputs"], "Native primary transferred a fraction")
    fractional = primary["changed_quiet_equal_load_swap"]["fractional_transfer_inputs"]
    require(len(fractional) == 12, "The quiet-swap comparison must move thirds on 12 inputs")
    excess = {"native_completed_quiet_services": [-3, 0, 0, 0], "changed_law_four_site_exchange": [0, -1, -1, -1]}
    measured = {}
    for arm, charged in excess.items():
        records = {record["partner"]: record for record in control["observer_joint_records"][arm]}
        require(set(records) == {"upper", "lower"}, f"Missing outcome in {arm}")
        measured[arm] = records["upper"]["regional_excess_thirds"]
        require(measured[arm] == charged, f"Wrong charged contrast in {arm}")
        require(records["lower"]["regional_excess_thirds"] == [0, 0, 0, 0], f"Wrong zero contrast in {arm}")
        require(sum(record["count"] for record in records.values()) == control["shots_per_arm"],
                f"Incomplete simulated counts in {arm}")
        require(all(F(str(record["exact_joint_probability"])) == HALF for record in records.values()),
                f"Wrong exact probabilities in {arm}")
    require(sector["paired_heralds"] == {"reachable_paired_words": 240, "shared_operation_branches": 5160,
                                         "disjoint_cut_comparisons": 19440}, "Paired replay count changed")
    return {"primary_endpoint_changes_thirds": [-3, 0, 3], "quiet_swap_fractional_inputs": len(fractional),
            "regional_excess_thirds": measured, "paired_herald_audit": sector["paired_heralds"]}


def headline(receipts):
    return {
        "filing": "HOLD",
        "unit": "e unless stated",
        "level202_disjoint_rims": enclosing_stations(receipts["enclosing-stations.json"]),
        "level1_gain_control": gain_sweep(receipts["gain-sweep-rer.json"]),
        "charge_table_alternatives": table_alternatives(receipts["topology-closeout.json"]),
        "level202_spatial_periods": spatial_periods(receipts["spatial-degree.json"]),
        "catalogue_rank1_booking": lepton_booking(receipts["lepton-cut.json"]),
        "transport_controls": transport_controls(receipts["primary-charge-transport.json"],
                                                 receipts["fragmentation.json"], receipts["charge-sector.json"]),
    }


NAMES = ("enclosing-stations.json", "gain-sweep-rer.json", "topology-closeout.json", "spatial-degree.json",
         "lepton-cut.json", "primary-charge-transport.json", "fragmentation.json", "charge-sector.json")


def negative_controls(receipts):
    """Changed copies that the same checks must reject."""
    mutations = []

    def split_unit(r):
        # Replace the rank-49 outcome (-1, 0) by two sharp half readings.
        r["enclosing-stations.json"]["panels"][0]["joint_readings_and_weights_e"][0] = ["-1/2", "-1/2", "1/2"]
    mutations.append(("rank-49 receivers read two sharp halves", split_unit))

    def wrong_gain_one(r):
        # Shift one gain-one receiver reading by half a unit on the first Level 1 birth.
        term = r["gain-sweep-rer.json"]["level1_sphere"]["births"][0]["gains"][0]["terms"][0]
        term["receivers_after_route"]["near_birth_region"]["cut"] = "-1/2"
    mutations.append(("gain-one receiver reads half a unit", wrong_gain_one))

    def fewer_rims(r):
        r["enclosing-stations.json"]["panels"][1]["enrolled_seams_per_rim"].pop()
    mutations.append(("rank-5 release loses one disjoint rim", fewer_rims))

    report = []
    for label, mutate in mutations:
        changed = copy.deepcopy(receipts)
        mutate(changed)
        try:
            headline(changed)
        except ValueError as error:
            report.append({"mutation": label, "rejected": True, "reason": str(error)})
            continue
        raise ValueError(f"Negative control accepted: {label}")
    return report


def main():
    receipts = {name: read(name) for name in NAMES}
    result = headline(receipts)
    result["negative_controls"] = negative_controls(receipts)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
