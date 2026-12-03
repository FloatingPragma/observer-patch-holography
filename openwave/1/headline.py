"""Recompute the Row 1 headline from deposited signed observer receipts."""

from fractions import Fraction
import json
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return json.loads((DATA / name).read_text())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def signed_sums(cuts, regions, chart):
    require(len(cuts) == len(regions), "Missing boundary record")
    sums = []
    for cut, region in zip(cuts, regions, strict=True):
        records = cut["outward_and_reversed_thirds"]
        pairs = [(source, peer) for source, peer, _, _ in records]
        expected = {(source, peer) for source in region for peer in chart[str(source)]["neighbours"]
                    if peer not in region}
        require(len(pairs) == len(set(pairs)) and set(pairs) == expected, "Incomplete or repeated cut seam")
        total = Fraction(0)
        for _, _, outward, reversed_copy in records:
            flux = Fraction(outward)
            require(flux == -Fraction(reversed_copy), "Reciprocal readings disagree")
            total += flux
        require(total == Fraction(cut["cut_charge_thirds"]), "Incorrect deposited cut sum")
        sums.append(total)
    return sums


def headline():
    lepton = read("lepton-cut.json")
    regions = lepton["enclosures"]
    chart = lepton["archive"]["recorded_chart"]
    require(len(regions) == 4, "Expected two cuts at each end")
    source, partner, receiver = lepton["archive"]["owners"]
    require(regions[0] == [source] and regions[2] == [receiver], "Mismatched booking")
    require(set(regions[0]) < set(regions[1]) and set(regions[2]) < set(regions[3]), "Cuts must be nested")
    require(set(regions[1]).isdisjoint(regions[3]), "Source and receiver overlap")
    require(all(partner not in region for region in regions), "Cut includes the held partner")

    stops = {
        "after_formation": [-3, -3, 0, 0],
        "after_delivery": [0, 0, -3, -3],
        "after_completed_quiet_contacts": [0, 0, -3, -3],
    }
    readings = {}
    for herald, receipt in lepton["outcomes"].items():
        readings[herald] = {}
        require(Fraction(receipt["exact_formation_weight"]) == Fraction(1, 2), "Wrong herald weight")
        for stop, expected in stops.items():
            if herald == "upper":
                expected = [0, 0, 0, 0]
            observed = signed_sums(receipt[stop], regions, chart)
            require(observed == expected, f"{herald} herald differs at {stop}")
            readings[herald][stop] = [int(value) for value in observed]
    require(set(lepton["outcomes"]) == {"lower", "upper"}, "Missing herald")
    half = signed_sums(lepton["separately_prepared_half_flux_meter_control"], regions, chart)
    require(half == [Fraction(-3, 2)] * 4, "Half-flux control was not resolved")

    primary = read("primary-charge-transport.json")
    require(primary["ordered_inputs"] == 49 and primary["quiet_inputs"] == 47, "Incomplete primary input table")
    require(primary["native_primary"]["endpoint_changes_in_thirds"] == [-3, 0, 3], "Unexpected charge transfer")
    require(not primary["native_primary"]["fractional_transfer_inputs"], "Native primary transferred a fraction")
    require(primary["changed_quiet_equal_load_swap"]["fractional_transfer_inputs"], "No fractional comparison")

    control = read("fragmentation.json")
    excess = {
        "native_completed_quiet_services": [-3, 0, 0, 0],
        "changed_law_four_site_exchange": [0, -1, -1, -1],
    }
    measured_excess = {}
    for arm, charged in excess.items():
        records = {record["partner"]: record for record in control["observer_joint_records"][arm]}
        require(set(records) == {"upper", "lower"}, f"Missing outcome in {arm}")
        measured_excess[arm] = records["upper"]["regional_excess_thirds"]
        require(measured_excess[arm] == charged, f"Wrong charged contrast in {arm}")
        require(records["lower"]["regional_excess_thirds"] == [0, 0, 0, 0], f"Wrong zero contrast in {arm}")
        require(sum(record["count"] for record in records.values()) == control["shots_per_arm"],
                f"Incomplete simulated counts in {arm}")
        require(all(Fraction(str(record["exact_joint_probability"])) == Fraction(1, 2)
                    for record in records.values()), f"Wrong exact probabilities in {arm}")

    sector = read("charge-sector.json")
    require(sector["paired_heralds"] == {"reachable_paired_words": 240, "shared_operation_branches": 5160,
                                          "disjoint_cut_comparisons": 19440}, "Paired replay count changed")
    return {
        "unit": "e/3",
        "lower_herald_cut_sums": readings["lower"],
        "upper_herald_cut_sums": readings["upper"],
        "prepared_half_cut_sums": [str(reading) for reading in half],
        "native_and_changed_regional_excess": measured_excess,
        "paired_herald_audit": sector["paired_heralds"],
        "filing": "HOLD",
    }


if __name__ == "__main__":
    print(json.dumps(headline(), indent=2))
